.ame_health_fixture = function() {
	matrix(c(NA, 1, 0, 1, 0, NA, 1, 0, 1, 0, NA, 0, 0, 1, 1, NA), 4L)
}
.ame_health_capture = function(expr) {
	warnings = character()
	fit = withCallingHandlers(
		expr,
		warning = function(w) {warnings <<- c(warnings, conditionMessage(w));invokeRestart('muffleWarning')}
	)
	list(fit = fit, warnings = warnings)
}
.ame_health_fit = function() {
	ame(
		Y = .ame_health_fixture(),
		family = 'binary',
		R = 0L,
		dcor = TRUE,
		burn = 10L,
		nscan = 50L,
		odens = 5L,
		verbose = FALSE,
		gof = FALSE,
		seed = 47337341L
	)
}

test_that('AME reports full-sweep clean numerical health', {
	got = .ame_health_capture(.ame_health_fit())
	expect_true(all(got$fit$sampler_health$numerical_failures == 0))
	expect_true(all(got$fit$sampler_health$prior_bound_rejections == 0))
	expect_equal(got$fit$sampler_health_iterations, 60L)
	expect_false(any(grepl('Numerical sampling failures', got$warnings, fixed = TRUE)))
})
