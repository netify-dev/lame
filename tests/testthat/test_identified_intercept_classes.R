# fits with an intercept, a positive rank and a margin off record the average of U G V' in UV_MEAN

library(lame)

skip_on_cran()

ic_panel = function(n = 10L, TT = 3L, seed = 3) {
	set.seed(seed)
	act = sprintf("a%02d", seq_len(n))
	U0 = matrix(rnorm(n * 2, 0.5), n)
	Y = lapply(seq_len(TT), function(t) {
		y = 0.2 + U0 %*% t(U0) + matrix(rnorm(n * n), n)
		diag(y) = NA
		dimnames(y) = list(act, act)
		y
	})
	names(Y) = paste0("t", seq_len(TT))
	Y
}
ic_po = posterior_options(save_UV = TRUE, thin_UV = 1)
ic_lame = function(Y, ...) suppressWarnings(suppressMessages(lame(
	Y,
	burn = 20,
	nscan = 100,
	odens = 5,
	chains = 1,
	seed = 1,
	verbose = FALSE,
	posterior_opts = ic_po,
	...
)))
ic_ame = function(Y, ...) suppressWarnings(suppressMessages(ame(
	Y,
	burn = 20,
	nscan = 100,
	odens = 5,
	chains = 1,
	seed = 1,
	verbose = FALSE,
	posterior_opts = ic_po,
	...
)))
# the average of each stored draw's product over the actors' cells
ic_avg = function(fit) {
	vapply(seq_len(dim(fit$U_samples)[3L]), function(s) {
		sum(colMeans(matrix(fit$U_samples[, , s], dim(fit$U_samples)[1L])) *
				colMeans(matrix(fit$V_samples[, , s], dim(fit$V_samples)[1L])))
	}, numeric(1))
}
ic_uvpm = function(fit) {
	S = dim(fit$U_samples)[3L]
	Reduce(`+`, lapply(seq_len(S), function(s) {
		fit$U_samples[, , s] %*% t(fit$V_samples[, , s]) - fit$UV_MEAN[s, 1L]
	})) / S
}

test_that("a one-mode static fit with a margin off carries the panel average", {
	Y = ic_panel()
	f = ic_lame(Y, R = 2, cvar = FALSE)
	expect_equal(dim(f$UV_MEAN), c(nrow(f$BETA), 3L))
	expect_equal(colnames(f$UV_MEAN), names(Y))
	expect_identical(f$UV_MEAN[, 2L], f$UV_MEAN[, 1L])
	expect_identical(f$UV_MEAN[, 3L], f$UV_MEAN[, 1L])
	expect_equal(unname(f$UV_MEAN[, 1L]), ic_avg(f), tolerance = 1e-12)
	uvpm = if (length(dim(f$UVPM)) == 3L) f$UVPM[, , 1L] else f$UVPM
	expect_equal(unname(uvpm), unname(ic_uvpm(f)), tolerance = 1e-10)
})

test_that("ame() with a margin off carries the average; with both margins on it has no record", {
	Y = ic_panel()[[1L]]
	a = ic_ame(Y, R = 2, cvar = FALSE)
	expect_equal(dim(a$UV_MEAN), c(nrow(a$BETA), 1L))
	expect_equal(unname(a$UV_MEAN[, 1L]), ic_avg(a), tolerance = 1e-12)
	expect_equal(unname(a$UVPM), unname(ic_uvpm(a)), tolerance = 1e-10)
	expect_null(ic_ame(Y, R = 2)$UV_MEAN)
})

test_that("every margin on, rank 0 and data-induced ordinal cutpoints leave the intercept as drawn", {
	Y = ic_panel()
	expect_null(ic_lame(Y, R = 2)$UV_MEAN)
	expect_null(ic_lame(Y, R = 0, cvar = FALSE)$UV_MEAN)
	Yo = lapply(Y, function(y) {
		z = findInterval(y, stats::quantile(y, c(0.25, 0.5, 0.75), na.rm = TRUE))
		z[is.na(y)] = NA
		dim(z) = dim(y)
		dimnames(z) = dimnames(y)
		z
	})
	expect_null(ic_lame(Yo, R = 2, family = "ordinal", intercept = TRUE, cvar = FALSE)$UV_MEAN)
	fx = ic_lame(Yo, R = 2, family = "ordinal", intercept = TRUE, cvar = FALSE, ordinal_cutpoints = "explicit")
	expect_equal(dim(fx$UV_MEAN), c(nrow(fx$BETA), 3L))
})

test_that("an intercept path with every margin off carries each period's average", {
	Y = ic_panel()
	f = ic_lame(Y, R = 1, rvar = FALSE, cvar = FALSE, dynamic_ab = TRUE)
	expect_equal(length(dim(f$BETA)), 3L)
	expect_equal(dim(f$UV_MEAN), c(dim(f$BETA)[1L], 3L))
	# the positions are static, so each period's average is the panel's
	expect_equal(unname(f$UV_MEAN[, 1L]), ic_avg(f), tolerance = 1e-12)
})
