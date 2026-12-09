test_that("explicit ordinal supported correlation preserves independent model restrictions", {
	set.seed(47327732)
	before = .Random.seed
	expect_silent(lame:::.lame_explicit_ordinal_support(
		"ordinal", "explicit", FALSE,
		FALSE, TRUE
	))
	expect_error(
		lame:::.lame_explicit_ordinal_support(
			"ordinal", "explicit", FALSE,
			FALSE, FALSE, .2
		),
		class = "lame_explicit_ordinal_correlation"
	)
	expect_error(
		lame:::.lame_explicit_ordinal_support(
			"ordinal", "explicit", TRUE,
			FALSE, FALSE
		),
		class = "lame_explicit_ordinal_mode"
	)
	expect_silent(lame:::.lame_explicit_ordinal_support(
		"ordinal", "explicit", FALSE,
		TRUE, TRUE
	))
	expect_identical(.Random.seed, before)
})
