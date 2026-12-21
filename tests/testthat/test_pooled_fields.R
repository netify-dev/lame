# The fit of several chains is assembled from the first chain's fit, so a field nobody pools is silently the
# first chain's alone (R248-R253: the snap probabilities, the mean path of moving coefficients, the move
# records and others were). Every field of the pooled fit is compared with the same field of each chain,
# over the kinds of model: none may be the first chain's alone or be lost, outside a short list of fields
# that describe one chain; and the fields that are posterior means are the mean over the chains.

pf_panel = function(fam, sym = FALSE, bip = FALSE, n = 12L, nt = 3L) lapply(seq_len(nt), function(t) {
	nc = if (bip) 9L else n
	u = rnorm(n); v = if (bip) rnorm(nc) else u
	z = outer(u, v) * 0.6 + matrix(rnorm(n * nc), n)
	if (sym) z = (z + t(z)) / 2
	y = switch(fam, normal = z, binary = 1 * (z > 0.3), poisson = matrix(rpois(n * nc, exp(0.3 * z)), n),
		ordinal = matrix(findInterval(z, c(-0.5, 0.5)), n))
	if (sym) y[lower.tri(y)] = t(y)[lower.tri(y)]
	if (!bip) diag(y) = NA
	dimnames(y) = list(sprintf("a%02d", seq_len(n)), if (bip) sprintf("b%02d", seq_len(nc)) else sprintf("a%02d", seq_len(n)))
	y
})
pf_x = function(Y) lapply(Y, function(y) array(rnorm(length(y)), c(dim(y), 1), dimnames = c(dimnames(y), list("x"))))

# the pooled fit and the list of its chains, from the same call
pf_fits = function(fn, ...) {
	args = list(..., burn = 20, nscan = 200, odens = 2, seed = 7, verbose = FALSE, plot = FALSE, chains = 2, cores = 1)
	if (is.null(args$gof)) args$gof = FALSE
	quiet = function(e) suppressWarnings(suppressMessages(e))
	as_list = list(chain_extensions = 0); attr(as_list, "lame_chain_list") = TRUE
	list(
		pooled = quiet(do.call(fn, c(args, list(prior = list(chain_extensions = 0))))),
		chains = quiet(do.call(fn, c(args, list(prior = as_list))))
	)
}

# fields that describe one chain: the pooled fit keeps the first chain's (the call's seed and refit record,
# its last state) or none (the chain's number, its running summary, its tempered checkpoint)
pf_one_chain = c("start_vals", "refit_options", "seed", "chain_id", "chain_summary", "tempered_checkpoint")
# fields that are posterior means: the pooled one is the mean over chains of equal length
pf_means = c("APM", "BPM", "UVPM", "ULUPM", "a_dynamic", "b_dynamic", "a_level", "b_level", "beta_path", "mu_beta",
	"rho_beta", "sigma_beta", "snap_prob", "snap_prob_v")

pf_check = function(label, fn, ...) {
	f = pf_fits(fn, ...)
	P = f$pooled; C = f$chains
	expect_identical(length(C), 2L, label = label)
	alone = lost = off = character(0)
	for (nm in union(names(P), names(C[[1]]))) {
		p = P[[nm]]; c1 = C[[1]][[nm]]; c2 = C[[2]][[nm]]
		if (is.null(c1) || nm %in% pf_one_chain) next
		if (is.null(p)) { lost = c(lost, nm); next }
		if (!identical(c1, c2) && identical(p, c1)) alone = c(alone, nm)
		if (nm %in% pf_means && is.numeric(p) && is.numeric(c2) && length(p) == length(c1)) {
			ok = is.finite(c1) & is.finite(c2)
			if (!isTRUE(all.equal(as.vector(p)[ok], (as.vector(c1)[ok] + as.vector(c2)[ok]) / 2, tolerance = 1e-8))) off = c(off, nm)
		}
	}
	expect_identical(alone, character(0), label = paste(label, ": fields that are the first chain's alone"))
	expect_identical(lost, character(0), label = paste(label, ": fields the pooled fit lost"))
	expect_identical(off, character(0), label = paste(label, ": posterior means that are not the mean over the chains"))
	invisible(f)
}

test_that("no field of a lame() fit of several chains is the first chain's alone", {
	skip_on_cran()
	set.seed(101)
	pf_check("normal R2 gof", lame, Y = pf_panel("normal"), family = "normal", R = 2, gof = TRUE)
	Yb = pf_panel("binary")
	pf_check("binary R2 X", lame, Y = Yb, Xdyad = pf_x(Yb), family = "binary", R = 2)
	pf_check("poisson R1 dynamic_ab", lame, Y = pf_panel("poisson"), family = "poisson", R = 1, dynamic_ab = TRUE)
	pf_check("ordinal R1", lame, Y = pf_panel("ordinal"), family = "ordinal", R = 1)
	pf_check("normal symmetric R2", lame, Y = pf_panel("normal", sym = TRUE), family = "normal", R = 2, symmetric = TRUE)
	pf_check("binary bipartite R1", lame, Y = pf_panel("binary", bip = TRUE), family = "binary", R = 1, mode = "bipartite")
	pf_check("binary dynamic ab uv", lame, Y = pf_panel("binary"), family = "binary", R = 2, dynamic_uv = TRUE, dynamic_ab = TRUE)
	Yn = pf_panel("normal")
	pf_check("normal dynamic_beta", lame, Y = Yn, Xdyad = pf_x(Yn), family = "normal", R = 1, dynamic_beta = TRUE)
	pf_check("binary symmetric tempered", lame, Y = pf_panel("binary", sym = TRUE), family = "binary", R = 1, symmetric = TRUE,
		sampler = "tempered", dynamic_ab = TRUE)
})

test_that("the snap probabilities of several chains are those of all their draws, in every storage mode", {
	skip_on_cran()
	set.seed(102)
	Y = pf_panel("normal")
	for (keep in c("none", "summary", "draws")) {
		f = pf_check(paste("snap", keep), lame, Y = Y, family = "normal", R = 1, dynamic_uv = TRUE, dynamic_uv_kind = "snap",
			keep_snap_draws = keep)
		P = f$pooled; C = f$chains
		expect_false(is.null(P$snap_prob), label = keep)
		if (keep != "none") {
			expect_equal(P$snap_draws_summary$mean, P$snap_prob, label = keep)
			expect_equal(P$snap_draws_summary$n, C[[1]]$snap_draws_summary$n + C[[2]]$snap_draws_summary$n, label = keep)
		}
		if (keep == "draws") expect_equal(unname(P$snap_prob), unname(apply(P$snap_draws, c(2, 3), mean)))
	}
})

test_that("no field of an ame() fit of several chains is the first chain's alone", {
	skip_on_cran()
	set.seed(103)
	pf_check("ame normal R2 gof", ame, Y = pf_panel("normal")[[1]], family = "normal", R = 2, gof = TRUE)
	pf_check("ame ordinal R1", ame, Y = pf_panel("ordinal")[[1]], family = "ordinal", R = 1)
	pf_check("ame binary bipartite R1", ame, Y = pf_panel("binary", bip = TRUE)[[1]], family = "binary", R = 1, mode = "bipartite")
	f = pf_check("ame symmetric R2", ame, Y = pf_panel("normal", sym = TRUE)[[1]], family = "normal", R = 2, symmetric = TRUE)
	# a symmetric fit has no receiver effects, on one chain or several
	expect_null(f$chains[[1]]$BPM_sd)
	expect_null(f$pooled$BPM_sd)
})

test_that("the move records of several chains add up", {
	skip_on_cran()
	set.seed(104)
	f = pf_fits(lame, Y = pf_panel("binary"), family = "binary", R = 2)
	for (nm in c("uv_split_move", "binary_scale_move")) {
		expect_false(is.null(f$pooled[[nm]]), label = nm)
		expect_identical(f$pooled[[nm]], f$chains[[1]][[nm]] + f$chains[[2]][[nm]], label = nm)
	}
	g = pf_fits(lame, Y = pf_panel("ordinal"), family = "ordinal", R = 1)
	expect_identical(g$pooled$ordinal_scale_move, g$chains[[1]]$ordinal_scale_move + g$chains[[2]]$ordinal_scale_move)
})
