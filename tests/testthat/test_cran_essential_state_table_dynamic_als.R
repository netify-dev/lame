library(lame)

# the part of the dynamic_als table that runs on CRAN: two states a release has broken, through every
# method: a fit that left out an actor with no observed cell (so the data have missing cells) and a
# two-mode panel, both with moving effects
test_that("dynamic_als fits: an actor left out and a two-mode panel through every method", {
	keep = c("an actor with no observed cell", "normal two-mode, moving effects")
	sts = Filter(function(s) s$name %in% keep, stt_states_dynamic_als())
	expect_length(sts, 2L)
	bad = stt_failures(stt_run(sts, stt_methods_dynamic_als(), stt_refusals_dynamic_als()))
	expect_identical(bad, character(0), info = paste(bad, collapse = "\n"))
})
