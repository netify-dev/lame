# fits without coefficients (no intercept, no covariates) carry pooled diagnostics,
# a gate over what they estimate, and summaries without an empty block

nc_fake_chain = function(seed, n = 200L) {
	set.seed(seed)
	list(
		BETA = matrix(numeric(0), n, 0L),
		VC = cbind(va = rexp(n), cab = rnorm(n), vb = rexp(n), rho = runif(n), ve = 1),
		family = "binary",
		mode = "unipartite"
	)
}

test_that("compute_mcmc_diagnostics() covers the variance components of chains without coefficients", {
	d = suppressMessages(compute_mcmc_diagnostics(list(nc_fake_chain(1), nc_fake_chain(2))))
	# ve equals one in a binary fit and is not reported
	expect_identical(d$param_names, c("va", "cab", "vb", "rho"))
	expect_identical(names(d$rhat), d$param_names)
	expect_true(all(is.finite(d$rhat)))
	expect_identical(d$n_samples, c(200L, 200L))
	expect_message(compute_mcmc_diagnostics(list(nc_fake_chain(1), nc_fake_chain(2))), "variance components")
	# identical chains are still recognised (on the variance components, BETA being empty in both)
	expect_warning(
		suppressMessages(compute_mcmc_diagnostics(list(nc_fake_chain(1), nc_fake_chain(1)))),
		"identical"
	)
})

test_that("the call of a model with no term at all reads Y ~ 0", {
	f = list(BETA = matrix(numeric(0), 10L, 0L), family = "binary", R = 0, rvar = FALSE, cvar = FALSE, dcor = FALSE)
	expect_identical(lame:::format_ame_call(f), "Y ~ 0, family = 'binary'")
	f$BETA = matrix(0, 10L, 1L, dimnames = list(NULL, "intercept"))
	expect_identical(lame:::format_ame_call(f), "Y ~ 1, family = 'binary'")
})

nc_data = function(family, kind, nt, seed) {
	set.seed(seed)
	nr = 9L; ncl = if (kind == "bip") 7L else 9L
	rn = paste0("r", seq_len(nr)); cn = if (kind == "bip") paste0("c", seq_len(ncl)) else rn
	one = function() {
		z = matrix(rnorm(nr * ncl), nr, ncl) + outer(rnorm(nr), rnorm(ncl), "+")
		if (kind == "sym") z = (z + t(z)) / 2
		y = switch(
			family,
			normal = z,
			binary = 1 * (z > 0),
			ordinal = matrix(cut(z, c(-Inf, -1, 0, 1, Inf), labels = FALSE), nr, ncl),
			poisson = matrix(rpois(nr * ncl, exp(0.3 * z)), nr, ncl)
		)
		if (kind == "sym") y[lower.tri(y)] = t(y)[lower.tri(y)]
		if (kind != "bip") diag(y) = NA
		dimnames(y) = list(rn, cn)
		y
	}
	if (nt == 0L) return(one())
	Y = lapply(seq_len(nt), function(t) one())
	names(Y) = paste0("t", seq_len(nt))
	Y
}

# the fit, with the warnings it raised
nc_fit = function(fun, family, kind, dyn, chains, seed) {
	a = list(
		Y = nc_data(family, kind, if (fun == "lame") 3L else 0L, seed),
		family = family,
		R = 1,
		intercept = FALSE,
		burn = 100,
		nscan = 600,
		odens = 5,
		chains = chains,
		cores = 1,
		seed = seed,
		verbose = FALSE,
		prior = list(chain_extensions = 0)
	)
	if (kind == "sym") a$symmetric = TRUE
	if (kind == "bip") a$mode = "bipartite"
	if (dyn == "uv") a$dynamic_uv = TRUE
	if (dyn == "ab") a$dynamic_ab = TRUE
	w = list()
	fit = withCallingHandlers(do.call(fun, a), warning = function(cnd) {
		w[[length(w) + 1L]] <<- cnd
		invokeRestart("muffleWarning")
	})
	list(fit = fit, warnings = w)
}

nc_vc_expected = function(family, kind) {
	vc = switch(kind, dir = c("va", "cab", "vb", "rho"), sym = "va", bip = c("va", "vb"))
	if (family %in% c("normal", "poisson")) vc = c(vc, "ve")
	vc
}

nc_cells = rbind(
	data.frame(
		fun = "lame",
		family = rep(c("normal", "binary", "ordinal", "poisson"), each = 3L),
		kind = rep(c("dir", "sym", "bip"), 4L),
		dyn = c(
			"static", "uv", "ab", "uv", "ab", "static", "ab", "static", "uv",
			"static", "ab", "uv"
		),
		stringsAsFactors = FALSE
	),
	data.frame(
		fun = "ame",
		family = c("normal", "binary", "ordinal", "poisson"),
		kind = c("bip", "dir", "sym", "dir"),
		dyn = "static",
		stringsAsFactors = FALSE
	)
)

test_that("two-chain fits without coefficients carry diagnostics, a gate and a clean summary", {
	skip_on_cran()
	for (i in seq_len(nrow(nc_cells))) {
		cl = nc_cells[i, ]
		lab = paste(cl, collapse = " ")
		r = nc_fit(cl$fun, cl$family, cl$kind, cl$dyn, 2L, 10L + i)
		f = r$fit
		expect_false(any(vapply(r$warnings, inherits, logical(1), "lame_diagnostics_unavailable")), label = lab)
		expect_identical(dim(f$BETA)[2L], 0L, label = lab)
		vc = nc_vc_expected(cl$family, cl$kind)
		expect_identical(f$diagnostics$param_names, vc, label = lab)
		expect_identical(f$diagnostics$n_chains, 2L, label = lab)
		# the gate monitors the variance components, the positions' products and the moving terms
		# (per period when they move)
		expect_true(all(vc %in% f$rhat$parameter), label = lab)
		expect_true(any(startsWith(f$rhat$parameter, "a_rms")), label = lab)
		expect_true(any(startsWith(f$rhat$parameter, "uv_rms")), label = lab)
		if (cl$dyn == "uv") expect_true(all(c("rho_uv", "sigma_uv") %in% f$rhat$parameter), label = lab)
		if (cl$dyn == "ab") expect_true(all(c("rho_ab", "sigma_ab") %in% f$rhat$parameter), label = lab)
		expect_identical(compute_mcmc_diagnostics(f), f$diagnostics, label = lab)
		s = summary(f)
		expect_true(isTRUE(s$diagnostics$gate), label = lab)
		expect_true(all(c("Rhat", "Threshold", "ESS") %in% colnames(s$variance)), label = lab)
		out = paste(capture.output(print(s)), collapse = "\n")
		expect_match(out, "None: the model has no intercept and no covariates", fixed = TRUE, label = lab)
		expect_match(out, "between-chain gate", fixed = TRUE, label = lab)
		expect_false(grepl("Y ~ ,", out, fixed = TRUE), label = lab)
		expect_false(grepl("Estimate StdError z_value", out, fixed = TRUE), label = lab)
		expect_no_error(capture.output(print(f)))
		expect_no_error(suppressWarnings(coef(f)))
		expect_no_error(suppressWarnings(confint(f)))
	}
})

test_that("one-chain fits without coefficients print no coefficient table and no gate block", {
	skip_on_cran()
	for (i in c(1L, 5L, 9L, 13L)) {
		cl = nc_cells[i, ]
		lab = paste(cl, collapse = " ")
		r = nc_fit(cl$fun, cl$family, cl$kind, cl$dyn, 1L, 40L + i)
		expect_false(any(vapply(r$warnings, inherits, logical(1), "lame_diagnostics_unavailable")), label = lab)
		expect_null(r$fit$diagnostics)
		out = paste(capture.output(print(summary(r$fit))), collapse = "\n")
		expect_match(out, "None: the model has no intercept and no covariates", fixed = TRUE, label = lab)
		expect_false(grepl("between-chain gate", out, fixed = TRUE), label = lab)
	}
})
