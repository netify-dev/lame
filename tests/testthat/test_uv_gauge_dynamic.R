# the gauge of dynamic position paths, drawn unless prior$uv_split_move is FALSE
skip_on_cran()

test_that('the gauge draws keep a degenerate state and lame() runs them only with the switch on', {
	set.seed(9131)
	n = 10L; rn = sprintf('a%02d', 1:n)
	Y = lapply(1:3, function(t) { y = matrix(rnorm(n * n), n) + tcrossprod(matrix(rnorm(2 * n), n), matrix(rnorm(2 * n), n)); diag(y) = NA; dimnames(y) = list(rn, rn); y })
	names(Y) = paste0('t', 1:3)
	# the gauge is drawn every sweep and recorded in fit$uv_split_move; FALSE leaves both out
	local_mocked_bindings(
		.lame_chain_moving = function(fit, ...) data.frame(parameter = character(0), text = character(0)),
		.package = 'lame'
	)
	fit = function(prior) suppressWarnings(suppressMessages(lame(
		Y, family = 'normal', R = 2L, dynamic_uv = TRUE, burn = 5, nscan = 10, odens = 1, seed = 2,
		verbose = FALSE, gof = FALSE, plot = FALSE, prior = prior, chains = 1L
	)))
	on = fit(list())
	expect_equal(unname(on$uv_split_move[["visits"]]), 15)
	expect_gt(on$uv_split_move[["moved"]], 0)
	expect_null(fit(list(uv_split_move = FALSE))$uv_split_move)
})
