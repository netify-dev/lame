# essential CRAN checks, run without skip_on_cran()
# the larger suite runs locally with devtools::test()

# minimal MCMC settings for speed
burn = 5
nscan = 25
odens = 5

# ame unipartite binary

test_that("ame fits a unipartite binary model", {
	set.seed(6886)
	n = 15
	Y = matrix(rbinom(n * n, 1, 0.3), n, n)
	diag(Y) = NA
	rownames(Y) = colnames(Y) = paste0("n", 1:n)

	fit = ame(
		Y,
		R = 2,
		family = "binary",
		burn = burn,
		nscan = nscan,
		odens = odens,
		verbose = FALSE
	)

	expect_s3_class(fit, "ame")
	expect_equal(nrow(fit$BETA), nscan / odens)
	expect_equal(ncol(fit$YPM), n)
	expect_true(all(is.finite(fit$BETA)))
})

# ame bipartite binary

test_that("ame fits a bipartite binary model", {
	set.seed(6886)
	nA = 12; nB = 8
	Y = matrix(rbinom(nA * nB, 1, 0.3), nA, nB)
	rownames(Y) = paste0("R", 1:nA)
	colnames(Y) = paste0("C", 1:nB)

	fit = ame(
		Y,
		mode = "bipartite",
		R = 2,
		family = "binary",
		burn = burn,
		nscan = nscan,
		odens = odens,
		verbose = FALSE
	)

	expect_s3_class(fit, "ame")
	expect_equal(fit$mode, "bipartite")
	expect_equal(nrow(fit$U), nA)
	expect_equal(nrow(fit$V), nB)
	expect_equal(length(fit$APM), nA)
	expect_equal(length(fit$BPM), nB)
})

# simulate

test_that("simulate works for ame and lame", {
	set.seed(6886)
	n = 10
	Y = matrix(rbinom(n * n, 1, 0.3), n, n)
	diag(Y) = NA
	rownames(Y) = colnames(Y) = paste0("n", 1:n)

	fit = ame(
		Y,
		R = 2,
		family = "binary",
		burn = burn,
		nscan = nscan,
		odens = odens,
		verbose = FALSE
	)

	sims = simulate(fit, nsim = 3)
	expect_true(is.list(sims$Y))
	expect_equal(length(sims$Y), 3)
	expect_true(all(sims$Y[[1]] %in% c(0, 1, NA)))
})

# plotting functions

test_that("plotting functions produce ggplot objects", {
	set.seed(6886)
	n = 10
	Y = matrix(rnorm(n * n), n, n)
	diag(Y) = NA
	rownames(Y) = colnames(Y) = paste0("n", 1:n)

	fit = ame(
		Y,
		R = 2,
		family = "normal",
		burn = burn,
		nscan = nscan,
		odens = odens,
		verbose = FALSE
	)

	p1 = trace_plot(fit)
	expect_true(inherits(p1, "gg") || inherits(p1, "patchwork"))

	p2 = gof_plot(fit)
	expect_true(inherits(p2, "gg") || inherits(p2, "patchwork"))

	p3 = uv_plot(fit)
	expect_true(inherits(p3, "gg"))

	p4 = ab_plot(fit, effect = "sender")
	expect_true(inherits(p4, "gg"))
})

# latent positions

test_that("latent_positions returns tidy data frame", {
	set.seed(6886)
	n = 10
	Y = matrix(rnorm(n * n), n, n)
	diag(Y) = NA
	rownames(Y) = colnames(Y) = paste0("n", 1:n)

	fit = ame(
		Y,
		R = 2,
		family = "normal",
		burn = burn,
		nscan = nscan,
		odens = odens,
		verbose = FALSE
	)

	lp = latent_positions(fit)
	expect_true(is.data.frame(lp))
	expect_true("actor" %in% names(lp))
	expect_true("dimension" %in% names(lp))
	expect_true("value" %in% names(lp))
	expect_true("type" %in% names(lp))
})

# input validation

test_that("ame rejects non-square Y for unipartite", {
	Y = matrix(1, 5, 3)
	expect_error(ame(Y, family = "normal", burn = 1, nscan = 1, odens = 1))
})

test_that("check_format validates lame inputs", {
	expect_error(check_format(Y = matrix(1, 5, 5)))
	Y_list = list(matrix(1, 5, 5), matrix(1, 5, 5))
	expect_error(check_format(Y = Y_list, Xdyad = list(matrix(1, 5, 5))))
})

# GOF helpers

test_that("gof_stats returns named vector", {
	set.seed(6886)
	Y = matrix(rbinom(100, 1, 0.3), 10, 10)
	diag(Y) = NA
	stats = gof_stats(Y)
	expect_true(is.numeric(stats))
	expect_true(length(stats) >= 4)
	expect_true("sd.rowmean" %in% names(stats))
})

test_that("gof_stats ignores unipartite diagonal values", {
	set.seed(6886)
	Y = matrix(rnorm(100), 10, 10)
	diag(Y) = NA
	Y_diag = Y
	diag(Y_diag) = seq(1000, 10000, length.out = nrow(Y_diag))

	expect_equal(gof_stats(Y_diag), gof_stats(Y), tolerance = 1e-12)
})

test_that("gof_stats_bipartite returns named vector", {
	set.seed(6886)
	Y = matrix(rbinom(80, 1, 0.3), 10, 8)
	stats = gof_stats_bipartite(Y)
	expect_true(is.numeric(stats))
	expect_true("sd.rowmean" %in% names(stats))
	expect_true("four.cycles" %in% names(stats))
})

test_that("bipartite ame GOF first row is observed", {
	set.seed(6886)
	nA = 12; nB = 8
	Y = matrix(rbinom(nA * nB, 1, 0.3), nA, nB)
	rownames(Y) = paste0("R", 1:nA)
	colnames(Y) = paste0("C", 1:nB)

	fit = ame(
		Y,
		mode = "bipartite",
		R = 2,
		family = "binary",
		burn = burn,
		nscan = nscan,
		odens = odens,
		verbose = FALSE
	)

	obs = gof_stats(Y, mode = "bipartite")
	expect_equal(unname(fit$GOF[1, ]), unname(obs))
})

test_that("bipartite ame list custom_gof uses simulated networks", {
	set.seed(6886)
	nA = 8; nB = 7
	Y = matrix(rnorm(nA * nB), nA, nB)
	rownames(Y) = paste0("R", 1:nA)
	colnames(Y) = paste0("C", 1:nB)

	fit = ame(
		Y,
		mode = "bipartite",
		R = 0,
		family = "normal",
		burn = burn,
		nscan = nscan,
		odens = odens,
		gof = TRUE,
		custom_gof = list(total = function(Y) sum(Y, na.rm = TRUE)),
		verbose = FALSE
	)

	expect_true("total" %in% colnames(fit$GOF))
	expect_true(any(abs(fit$GOF[-1, "total"] - fit$GOF[1, "total"]) > 1e-8))
})

# utility functions

test_that("list_to_array converts Y list to 3D array", {
	set.seed(6886)
	n = 8
	nms = paste0("n", 1:n)
	Y_list = list(
		matrix(rnorm(n * n), n, n, dimnames = list(nms, nms)),
		matrix(rnorm(n * n), n, n, dimnames = list(nms, nms))
	)
	diag(Y_list[[1]]) = diag(Y_list[[2]]) = NA

	arr = list_to_array(
		actors = nms,
		Y = Y_list,
		Xdyad = NULL,
		Xrow = NULL,
		Xcol = NULL
	)
	expect_equal(length(dim(arr$Y)), 3)
	expect_equal(dim(arr$Y)[3], 2)
})

test_that("el2sm rebuilds the sociomatrix of an edge list", {
	set.seed(6886)
	n = 6
	Y = matrix(rbinom(n * n, 1, 0.3), n, n)
	diag(Y) = 0
	rownames(Y) = colnames(Y) = paste0("n", 1:n)

	el = which(Y != 0, arr.ind = TRUE)

	Y2 = el2sm(el)
	expect_equal(dim(Y2), dim(Y))
})

test_that("el2sm reads a data frame column by column and places an undirected tie once", {
	# numeric ids beside a text column, as a file has them: the actors are the ids, not their padded print
	d = data.frame(from = c(1, 2, 10, 5), to = c(2, 5, 1, 1), w = c(1, 2, 3, 4),
		date = c("2001-02-01", "2001-03-01", "2001-01-05", "2001-04-01"))
	m = el2sm(d, actors = 1:10)
	expect_identical(dim(m), c(10L, 10L))
	expect_identical(rownames(m), as.character(1:10))
	expect_equal(m[cbind(d$from, d$to)], d$w)
	expect_equal(sum(m, na.rm = TRUE), sum(d$w))
	expect_identical(m, el2sm(as.matrix(d[, 1:3]), actors = 1:10))
	# without `actors` fewer than half of the numbers 1 to 10 occur, so the ids are the actors that appear
	m = suppressMessages(el2sm(d))
	expect_identical(rownames(m), c("1", "2", "5", "10"))
	expect_equal(m[cbind(as.character(d$from), as.character(d$to))], d$w)
	# names, as text or as factors whose levels are not in alphabetical order
	e = data.frame(from = c("b", "a", "c"), to = c("a", "c", "b"), w = c(1, 2, 3), when = c("x", "y", "z"), stringsAsFactors = FALSE)
	f = e
	f$from = factor(f$from, levels = c("c", "b", "a")); f$to = factor(f$to, levels = c("b", "c", "a"))
	expect_identical(el2sm(e), el2sm(f))
	expect_identical(rownames(el2sm(e)), c("a", "b", "c"))
	expect_equal(el2sm(e)["b", "a"], 1)
	expect_equal(el2sm(e)["a", "c"], 2)
	# an undirected list: each tie once, or both directions of it, give the same matrix
	once = data.frame(from = c("a", "b"), to = c("b", "c"), w = c(1, 3))
	twice = data.frame(from = c("a", "b", "b", "c"), to = c("b", "a", "c", "b"), w = c(1, 1, 3, 3))
	u = el2sm(once, directed = FALSE)
	expect_identical(u, el2sm(twice, directed = FALSE))
	expect_equal(c(u["a", "b"], u["b", "a"], u["b", "c"], u["c", "b"], u["a", "c"]), c(1, 1, 3, 3, 0))
	# a tie listed twice with one weight is that tie; with two weights it is refused
	expect_identical(el2sm(rbind(once, once)), el2sm(once))
	expect_error(el2sm(data.frame(from = c("a", "a"), to = c("b", "b"), w = c(2, 3))), class = "lame_el2sm_repeated")
	expect_error(el2sm(data.frame(from = c("a", "b"), to = c("b", "a"), w = c(2, 3)), directed = FALSE), class = "lame_el2sm_repeated")
	# the example of the help page: a matrix of positions and weights
	set.seed(1)
	Y = matrix(rpois(100, 0.5), 10, 10); diag(Y) = NA
	E = which(!is.na(Y) & Y != 0, arr.ind = TRUE)
	expect_equal(unname(el2sm(cbind(E, Y[E]), actors = 1:10)), Y)
})

# GOF with custom_gof

test_that("gof with custom_gof works for ame", {
	set.seed(6886)
	n = 12
	Y = matrix(rbinom(n * n, 1, 0.3), n, n)
	diag(Y) = NA
	rownames(Y) = colnames(Y) = paste0("n", 1:n)

	fit = ame(
		Y,
		R = 2,
		family = "binary",
		burn = burn,
		nscan = nscan,
		odens = odens,
		verbose = FALSE,
		posterior_opts = posterior_options(
			save_ab = TRUE, save_UV = TRUE, thin_ab = 1, thin_UV = 1
		)
	)

	custom_fn = function(Y) {
		c(density = mean(Y, na.rm = TRUE))
	}

	result = gof(fit, custom_gof = custom_fn, nsim = 3, verbose = FALSE)
	expect_true(is.matrix(result))
	expect_true("density" %in% colnames(result))
	expect_true(nrow(result) >= 2)
})

test_that("gof with custom_gof works for lame", {
	set.seed(6886)
	n = 10; n_time = 2
	Y_list = lapply(1:n_time, function(t) {
		Y = matrix(rbinom(n * n, 1, 0.2), n, n)
		diag(Y) = NA
		rownames(Y) = colnames(Y) = paste0("n", 1:n)
		Y
	})

	fit = lame(
		Y_list,
		R = 0,
		family = "binary",
		burn = burn,
		nscan = nscan,
		odens = odens,
		verbose = FALSE,
		plot = FALSE,
		posterior_opts = posterior_options(save_ab = TRUE, thin_ab = 1)
	)

	custom_fn = function(Y) {
		c(density = mean(Y, na.rm = TRUE))
	}

	result = gof(fit, custom_gof = custom_fn, nsim = 3, verbose = FALSE)
	expect_true(is.matrix(result))
	expect_true("density" %in% colnames(result))
})

# the fit check of a fast fit draws its replicates from the approximate posterior

test_that("gof_plot and gof of a fast fit run silently on posterior replicates", {
	set.seed(6886)
	n = 12
	Y = matrix(rbinom(n * n, 1, 0.3), n, n)
	diag(Y) = NA
	rownames(Y) = colnames(Y) = paste0("n", 1:n)
	fit = suppressWarnings(ame_als(Y, R = 1, family = "binary", verbose = FALSE))
	expect_silent(p <- gof_plot(fit, nsim = 10, seed = 1))
	expect_s3_class(p, "ggplot")
	expect_equal(nrow(p$data), 10L * 5L)
	expect_silent(G <- gof(fit, nsim = 10, verbose = FALSE))
	expect_identical(dim(G), c(11L, 5L))
	expect_identical(attr(G, "replication_method"), "approximate posterior")
	expect_identical(simulate(fit, nsim = 2, seed = 1, posterior = TRUE)$method, "approximate posterior")
})

# procrustes_align with a bipartite dynamic model

test_that("procrustes_align works for bipartite dynamic model", {
	set.seed(6886)
	nA = 8; nB = 6; n_time = 3
	Y_list = lapply(1:n_time, function(t) {
		Y = matrix(rbinom(nA * nB, 1, 0.3), nA, nB)
		rownames(Y) = paste0("R", 1:nA)
		colnames(Y) = paste0("C", 1:nB)
		Y
	})

	fit = lame(
		Y_list,
		mode = "bipartite",
		R = 2,
		family = "binary",
		dynamic_uv = TRUE,
		burn = burn,
		nscan = nscan,
		odens = odens,
		verbose = FALSE,
		plot = FALSE
	)

	aligned = procrustes_align(fit)
	expect_true(!is.null(aligned$U))
	expect_true(!is.null(aligned$V))
	expect_true(!is.null(aligned$G))
	expect_equal(length(dim(aligned$U)), 3)
	expect_equal(length(dim(aligned$V)), 3)
	expect_equal(dim(aligned$U)[1], nA)
	expect_equal(dim(aligned$V)[1], nB)
})

# fast fits: what the standard-error lines say, the persistence fields, the biplot scale and a
# prior summary of a saved record

fast_panel = function(n = 14, Tt = 1, family = "binary", seed = 6886) {
	set.seed(seed)
	one = function() {
		x = matrix(rnorm(n * n), n, n)
		a = rnorm(n, 0, 0.5)
		z = 0.5 * x + outer(a, a, "+") + matrix(rnorm(n * n), n, n)
		Y = switch(family, binary = 1 * (z > 0), normal = z, poisson = matrix(rpois(n * n, exp(z / 2)), n, n))
		diag(Y) = NA
		dimnames(Y) = dimnames(x) = list(paste0("n", 1:n), paste0("n", 1:n))
		list(Y = Y, X = array(x, c(n, n, 1), list(rownames(x), colnames(x), "x")))
	}
	d = lapply(seq_len(Tt), function(t) one())
	if (Tt == 1L) return(d[[1]])
	list(Y = lapply(d, `[[`, "Y"), X = lapply(d, `[[`, "X"))
}
footer = function(fit) gsub("\\s+", " ", paste(capture.output(print(summary(fit))), collapse = " "))

test_that("the standard-error lines of a fast fit name the hyperparameters its standard errors include", {
	d = fast_panel(family = "normal")
	fit = suppressWarnings(ame_als(d$Y, Xdyad = d$X, family = "normal", verbose = FALSE))
	# a normal fit without factors carries no hyperparameter term
	expect_identical(fit$eb$vcov_includes, character(0))
	expect_identical(fit$eb$vcov, fit$eb$vcov_cond)
	expect_match(footer(fit), "Standard errors: Laplace approximation (penalised Fisher information), conditional on the variance components; intervals are Wald +/- 1.96 se.", fixed = TRUE)
	expect_match(fit$meta$approximation_note, "Posterior draws come from ame()/lame() (MCMC).", fixed = TRUE)
	expect_false(grepl("For posterior summaries", fit$meta$approximation_note))

	d = fast_panel(family = "binary")
	fit = suppressWarnings(ame_als(d$Y, Xdyad = d$X, family = "binary", verbose = FALSE))
	inc = fit$eb$vcov_includes
	expect_true(all(c("va", "cab", "vb") %in% inc))
	# the term is in the covariance: without it the covariance is the conditional one
	expect_gt(max(abs(fit$eb$vcov - fit$eb$vcov_cond)), 0)
	old = options(lame.eb_scale_uncertainty = FALSE)
	fit0 = suppressWarnings(ame_als(d$Y, Xdyad = d$X, family = "binary", verbose = FALSE))
	options(old)
	expect_identical(fit0$eb$vcov_includes, character(0))
	expect_identical(fit0$eb$vcov, fit0$eb$vcov_cond)
	comps = intersect(c("va", "cab", "vb", "rho"), inc)
	txt = footer(fit)
	expect_match(txt, paste0("Standard errors: Laplace approximation (penalised Fisher information), including the uncertainty of the estimated variance components ",
		paste(comps[-length(comps)], collapse = ", "), " and ", comps[length(comps)], "; intervals are Wald +/- 1.96 se."), fixed = TRUE)
	expect_false(grepl("conditional on the variance components", txt))
	expect_match(footer(fit0), "conditional on the variance components; intervals", fixed = TRUE)
	expect_match(gsub("\\s+", " ", paste(capture.output(print(fit)), collapse = " ")), "including the uncertainty of the estimated variance components", fixed = TRUE)

	# a dynamic count fit carries the uncertainty of its noise variance and holds the others
	d = fast_panel(family = "poisson", Tt = 3)
	fit = suppressWarnings(lame(d$Y, Xdyad = d$X, family = "poisson", dynamic_ab = TRUE, method = "als", verbose = FALSE))
	inc = fit$eb$vcov_includes
	expect_true(all(inc %in% c("factor scale", "ve")))
	pr = gsub("\\s+", " ", paste(capture.output(print(fit)), collapse = " "))
	if ("ve" %in% inc) {
		expect_match(pr, "including the uncertainty of the estimated variance component ve, conditional on the other variance components", fixed = TRUE)
		expect_match(footer(fit), "including the uncertainty of the estimated variance component ve, given the other empirical-Bayes hyperparameters", fixed = TRUE)
	} else {
		expect_match(pr, "conditional on the variance components", fixed = TRUE)
	}
	expect_match(fit$meta$approximation_note, "Posterior draws come from lame() with method = \"mcmc\".", fixed = TRUE)
})

test_that("a fast fit with moving terms carries its persistence as rho_ab and rho_uv", {
	# the field is there whenever the model has the moving part, estimated or held, at the record's value
	carries = function(fit, field, rec) {
		expect_identical(fit[[field]], rec$persistence)
		expect_length(fit[[field]], 1L)
	}
	d = fast_panel(family = "binary", Tt = 3)
	fit = suppressWarnings(lame(d$Y, Xdyad = d$X, family = "binary", dynamic_ab = TRUE, method = "als", verbose = FALSE))
	carries(fit, "rho_ab", fit$eb$ab_dynamics)
	expect_false(any(c("rho_uv", "sigma_uv") %in% names(fit)))
	expect_equal(fit$sigma_ab, fit$eb$ab_dynamics$innovation_sd)
	# a sampler started from the fit starts its persistence at the record's value either way
	expect_identical(als_start_vals(fit)$rho_ab, fit$eb$ab_dynamics$persistence)

	# a panel with a rank-one product, so the positions are kept (a panel without one retires them)
	d = fast_panel(n = 10, family = "normal", Tt = 3)
	u = seq(-1.5, 1.5, length.out = 10)
	d$Y = lapply(d$Y, function(y) y + 1.5 * outer(u, rev(u)))
	fit = suppressWarnings(lame(d$Y, Xdyad = d$X, R = 1, family = "normal", dynamic_uv = TRUE, method = "als", verbose = FALSE))
	expect_equal(fit$R, 1)
	carries(fit, "rho_uv", fit$eb$uv_dynamics)
	expect_false("rho_ab" %in% names(fit))

	# a static fit has neither
	fit = suppressWarnings(lame_als(d$Y, Xdyad = d$X, R = 1, family = "normal", verbose = FALSE))
	expect_false(any(c("rho_ab", "rho_uv") %in% names(fit)))
})

test_that("the biplot draws the positions times one constant", {
	d = fast_panel(n = 15, family = "normal")
	fit = suppressWarnings(ame_als(d$Y, Xdyad = d$X, R = 2, family = "normal", verbose = FALSE))
	U = fit$U[, 1:2]; V = fit$V[, 1:2]
	for (vs in c(0.8, 1)) {
		pd = suppressMessages(uv_plot(fit, layout = "biplot", vscale = vs))$data
		rows = pd[pd$type == "Sender", ]
		cols = pd[pd$type == "Receiver", ]
		Ur = cbind(rows$x, rows$y)[match(rownames(U), rows$name), ]
		Vr = cbind(cols$x, cols$y)[match(rownames(V), cols$name), ]
		k = sum(Ur * U) / sum(U^2)
		expect_gt(k, 0)
		expect_equal(Ur, unname(k * U), tolerance = 1e-12)
		expect_equal(Vr, unname(vs * k * V), tolerance = 1e-12)
	}
})

test_that("prior_summary() takes a plain list that holds one fit", {
	d = fast_panel(family = "normal")
	fit = suppressWarnings(ame_als(d$Y, Xdyad = d$X, family = "normal", verbose = FALSE))
	rec = list(fit = fit, seed = 6886, secs = 1)
	expect_message(out_rec <- capture.output(prior_summary(rec)), "Using the fit in `rec$fit`.", fixed = TRUE)
	expect_identical(out_rec, capture.output(prior_summary(fit)))
	expect_message(capture.output(prior_summary(list(fit, 1))), "list(fit, 1)[[1]]", fixed = TRUE)
	# a record passed by value is named without printing it
	expect_message(capture.output(do.call(prior_summary, list(rec))), "Using the fit in `object$fit`.", fixed = TRUE)
	# any other list keeps the error
	msg = "No `prior_summary()` method for an object of class <list>."
	expect_error(prior_summary(list(a = fit, b = fit)), msg, fixed = TRUE)
	expect_error(prior_summary(list(seed = 1)), msg, fixed = TRUE)
	expect_error(prior_summary(1), "No `prior_summary()` method for an object of class <numeric>.", fixed = TRUE)
})
