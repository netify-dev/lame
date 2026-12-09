# the coefficient/additive-effect block against independent dense conditionals built cell by cell
skip_on_cran()

# dense conditional of (beta, a, b): each unordered pair is bivariate with covariance s2 [1 rho; rho 1], each diagonal cell
# has variance s2 (1 + rho), (a_i, b_i) ~ N(0, Sab), beta ~ N(m0, P0^-1); centering makes both actor margins sum to zero
.dense_block = function(Z, mX, Sab, rho, s2, P0, m0, center) {
	n = dim(Z)[1]; nt = dim(Z)[3]; p = dim(mX)[2]; rho = rep_len(rho, nt)
	q = p + 2 * n
	L = matrix(0, q, q); h = numeric(q)
	for (t in seq_len(nt)) {
		iS = solve(s2 * matrix(c(1, rho[t], rho[t], 1), 2))
		X = matrix(mX[, , t], n * n, p)
		row = function(i, j) {
			r = numeric(q); if (p) r[seq_len(p)] = X[i + (j - 1) * n, ]
			r[p + i] = 1; r[p + n + j] = 1; r
		}
		for (j in seq_len(n)) for (i in seq_len(j)) {
			if (i < j) {
				D = rbind(row(i, j), row(j, i)); y = c(Z[i, j, t], Z[j, i, t])
				L = L + t(D) %*% iS %*% D; h = h + drop(t(D) %*% iS %*% y)
			} else {
				d = row(i, i); v = s2 * (1 + rho[t])
				L = L + tcrossprod(d) / v; h = h + d * Z[i, i, t] / v
			}
		}
	}
	if (p) {
		L[seq_len(p), seq_len(p)] = L[seq_len(p), seq_len(p)] + P0
		h[seq_len(p)] = h[seq_len(p)] + drop(P0 %*% m0)
	}
	iSab = solve(Sab)
	for (i in seq_len(n)) { k = p + c(i, n + i); L[k, k] = L[k, k] + iSab }
	S = solve(L); mu = drop(S %*% h)
	if (center) {
		C = rbind(c(rep(0, p), rep(1, n), rep(0, n)), c(rep(0, p), rep(0, n), rep(1, n)))
		K = S %*% t(C) %*% solve(C %*% S %*% t(C))
		mu = mu - drop(K %*% C %*% mu); S = S - K %*% C %*% S
	}
	list(mean = mu, covariance = (S + t(S)) / 2)
}

.block_fixture = function(n = 5L, nt = 2L, p = 2L, seed = 1L) {
	set.seed(seed)
	Z = array(rnorm(n * n * nt), c(n, n, nt))
	mX = array(rnorm(n * n * p * nt), c(n * n, p, nt))
	if (p) mX[, 1L, ] = 1
	list(Z = Z, mX = mX, n = n, nt = nt, p = p)
}

test_that("rbeta_ab_fc uses the supplied coefficient prior and the dense law", {
	f = .block_fixture(n = 5L, nt = 1L, p = 2L, seed = 8L)
	X = precomputeX(array(f$mX[, , 1L], c(5L, 5L, 2L)))
	Z = f$Z[, , 1L]
	Sab = matrix(c(.6, .2, .2, .9), 2)
	P0 = matrix(c(2, .3, .3, 1), 2); m0 = c(.5, -1)
	ref = .dense_block(f$Z, f$mX, Sab, .35, 1.4, P0, m0, FALSE)
	set.seed(9)
	N = 4000L
	x = replicate(N, unlist(rbeta_ab_fc(Z, Sab, .35, X, 1.4, iV0 = P0, m0 = m0)))
	sd = sqrt(diag(ref$covariance))
	expect_lt(max(abs(rowMeans(x) - ref$mean) / (sd / sqrt(N))), 4.5)
	expect_lt(max(abs(cov(t(x)) - ref$covariance) / outer(sd, sd)), 0.1)
})

