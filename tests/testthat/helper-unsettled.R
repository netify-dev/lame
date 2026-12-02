# the fit that a call returns and the lame_chain_unsettled warning it signalled (NULL when none); other warnings are muffled
catch_unsettled = function(expr) {
	cond = NULL
	fit = withCallingHandlers(
		expr,
		lame_chain_unsettled = function(w) { cond <<- w; invokeRestart("muffleWarning") },
		warning = function(w) invokeRestart("muffleWarning")
	)
	list(fit = fit, cond = cond)
}
