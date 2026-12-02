# the senate cosponsorship panel: structure of the shipped object
skip_on_cran()

test_that("cosponsorship is a four-period two-mode binary panel", {
	data("cosponsorship", package = "lame", envir = environment())
	Y = cosponsorship$Y
	expect_identical(names(Y), paste0("congress_", 105:108))
	expect_identical(unname(sapply(Y, nrow)), c(92L, 102L, 98L, 89L))
	expect_true(all(sapply(Y, ncol) == 171L))
	expect_true(all(sapply(Y, function(y) all(y %in% c(0, 1)))))
	expect_true(all(sapply(Y, function(y) identical(colnames(y), colnames(Y[[1]])))))
})

test_that("every senator in the panel is in the senators table", {
	data("cosponsorship", package = "lame", envir = environment())
	sen = cosponsorship$senators
	seated = unique(unlist(lapply(cosponsorship$Y, rownames)))
	expect_identical(nrow(sen), 111L)
	expect_false(anyDuplicated(sen$name) > 0)
	expect_setequal(seated, sen$name)
	expect_true(all(sen$party %in% c("Democrat", "Republican")))
	expect_true(all(table(unlist(lapply(cosponsorship$Y, rownames))) >= 2))
})
