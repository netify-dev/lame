# mixing of the collapsed correlation draw and the coefficient draw with one margin off

ess_per_draw = function(x, ch) {
	if (is.null(ch) || length(ch) != length(x)) ch = rep(1L, length(x))
	sum(vapply(unique(ch), function(k) as.numeric(coda::effectiveSize(x[ch == k])), 0)) / length(x)
}

test_that('the dyadic correlation of a directed binary panel mixes at about one effective draw per stored draw', {
	skip_on_cran()
	data('YX_bin_list', package = 'lame')
	Y = lapply(YX_bin_list$Y, function(y) 1 * (y > 0))
	fit = suppressWarnings(lame(Y, Xdyad = YX_bin_list$X, R = 0, family = 'binary', verbose = FALSE))
	expect_identical(as.integer(fit$auto_extend$extensions), 0L)
	rho = fit$VC[, 'rho']
	expect_true(all(abs(rho) < 1))
	# given the latent responses alone the correlation moves slowly per sweep
	expect_gt(ess_per_draw(rho, fit$chain_indicator), 0.5)
})

test_that('row coefficients mix with the column margin switched off as with both margins', {
	skip_on_cran()
	data('dutchcollege', package = 'lame')
	actors = sprintf('S%02d', seq_len(nrow(dutchcollege$Y)))
	X_node = dutchcollege$X
	rownames(X_node) = actors
	Y = (dutchcollege$Y[, , 7] > 0) * 1
	diag(Y) = NA
	dimnames(Y) = list(actors, actors)
	fit = suppressWarnings(ame(
		Y,
		Xrow = X_node,
		Xcol = X_node,
		family = 'binary',
		R = 2,
		cvar = FALSE,
		verbose = FALSE
	))
	B = fit$BETA
	expect_true(all(fit$BPM == 0))
	row_cols = grep('_row$', colnames(B))
	expect_length(row_cols, 3)
	# effective draws per draw of the row coefficients
	for (j in row_cols) expect_gt(ess_per_draw(B[, j], fit$chain_indicator), 0.4)
})
