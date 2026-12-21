# panels and model switches shared by the law tests (test_level_law.R, test_covariate_law.R): a small
# panel with a dyadic, a row and a column covariate, none of them centred at zero
ll_panel = function(shift = 0, mode = "dir", family = "normal", n = 10, tt = 3, seed = 4) {
	set.seed(seed); m = if (mode == "bip") 8 else n
	rn = sprintf("a%02d", 1:n); cn = if (mode == "bip") sprintf("b%02d", 1:m) else rn; tn = paste0("t", 1:tt)
	ai = rnorm(n, 0, .6); bj = rnorm(m, 0, .6)
	xr = matrix(rnorm(n, 2), n, 1, dimnames = list(rn, "xr")); xc = matrix(rnorm(m, -1), m, 1, dimnames = list(cn, "xc"))
	Y = Xd = list()
	for (t in 1:tt) {
		x = matrix(rnorm(n * m, 3), n, m); if (mode == "sym") x = (x + t(x)) / 2
		z = 1 + .5 * (x - 3) + outer(ai, bj, "+") + matrix(rnorm(n * m), n, m) * (if (family == "normal") 1.5 else .5)
		if (mode == "sym") z = (z + t(z)) / 2
		y = if (family == "normal") z + shift else {
			k = matrix(rpois(n * m, exp(z - 1)), n, m); if (mode == "sym") k[lower.tri(k)] = t(k)[lower.tri(k)]; k
		}
		if (mode != "bip") diag(y) = NA
		dimnames(y) = list(rn, cn); Y[[t]] = y; Xd[[t]] = array(x, c(n, m, 1), dimnames = list(rn, cn, "x"))
	}
	names(Y) = names(Xd) = tn
	list(Y = Y, Xd = Xd, Xr = setNames(rep(list(xr), tt), tn), Xc = setNames(rep(list(xc), tt), tn))
}
# the model switches the law is checked under (X: d dyadic, r row, c column covariates)
ll_spec = list(
	base = list(), sym = list(symmetric = TRUE), nod = list(dcor = FALSE), bip = list(mode = "bipartite"),
	norv = list(rvar = FALSE), cov = list(X = "drc"), covsym = list(X = "dr", symmetric = TRUE),
	covbip = list(X = "drc", mode = "bipartite"), r2 = list(R = 2), r2sym = list(R = 2, symmetric = TRUE),
	r1bip = list(R = 1, mode = "bipartite"), drho = list(dynamic_rho = TRUE),
	dab = list(dynamic_ab = TRUE), dabcov = list(dynamic_ab = TRUE, X = "d"),
	dabbip = list(dynamic_ab = TRUE, mode = "bipartite", X = "d"), dabsym = list(dynamic_ab = TRUE, symmetric = TRUE),
	dbar1 = list(dynamic_beta = TRUE, X = "d"), dbrw1 = list(dynamic_beta = TRUE, dynamic_beta_kind = "rw1", X = "d"),
	dbrw2 = list(dynamic_beta = TRUE, dynamic_beta_kind = "rw2", X = "d"),
	dbmat = list(dynamic_beta = TRUE, dynamic_beta_kind = "matern32", X = "d"),
	dbdab = list(dynamic_beta = TRUE, dynamic_ab = TRUE, X = "d"), dbbip = list(dynamic_beta = TRUE, mode = "bipartite", X = "d"),
	dbint = list(dynamic_beta = "intercept", X = "d"), duv = list(dynamic_uv = TRUE, R = 1)
)
