# the compiled visits of the position moves give the draws of their R references from the same seed, to rounding

cpm_same = function(a, b) isTRUE(all.equal(a, b, tolerance = 1e-10))

test_that('the compiled tempered transition gives the draws of the R reference', {
	skip_on_cran()
	set.seed(3)
	n = 8L; N = 3L; R = 2L; rho = .85; off = c(0, .3, -.2); L = c(.8, -.5)
	U = lame:::.lame_uv_unit_paths(array(rnorm(n * R * N), c(n, R, N)), rho)
	Z = Yc = array(0, c(n, n, N))
	for (t in 1:N) {
		Ut = matrix(U[, , t], n, R); z = Ut %*% diag(L) %*% t(Ut) - 1.5 + matrix(rnorm(n * n, 0, .4), n)
		z[lower.tri(z)] = t(z)[lower.tri(z)]; Z[, , t] = z
		y = matrix(rpois(n * n, exp(z + off[t])), n); y[lower.tri(y)] = t(y)[lower.tri(y)]; diag(y) = NA; Yc[, , t] = y
	}
	Yc[1, 2, 1] = Yc[2, 1, 1] = NA; Yc[3, , 2] = Yc[, 3, 2] = NA
	yy = Yc; for (t in 1:N) yy[, , t][lower.tri(yy[, , t], TRUE)] = NA
	dt = lame:::.lame_temper_data(lame:::.lame_ltm_context(yy, 'poisson', 'sym', offset = off), n, N)
	bs = seq(1, .7, length.out = 6)
	run = function(engine, cycles) {
		if (identical(engine, 'r')) local_move_r_engine()
		set.seed(97)
		Zs = Z; Us = U; Ls = L
		out = vector('list', 4L)
		for (s in seq_along(out)) {
			o = lame:::.lame_uv_sym_temper(Us, Ls, Zs, dt, sample.int(2L, 1L), rho, 1, bs, cycles = cycles)
			if (o$accepted) { Zs = o$Z; Us = o$U; Ls = o$L }
			out[[s]] = list(Z = Zs, U = Us, L = Ls, acc = o$accepted, la = o$logacc)
		}
		out
	}
	for (cycles in 1:2) {
		a = run('r', cycles); b = run('cpp', cycles)
		expect_true(all(mapply(cpm_same, a, b)))
	}
})
