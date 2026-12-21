# round 16 (R164): every accepted prior name is in the help (R163, the Poisson cell step on very dispersed counts, is
# checked against the exact posterior in test_sampler_steps.R)

test_that("R164: every prior name ame() and lame() accept is named in their help", {
	skip_on_cran()
	rd = tryCatch(tools::Rd_db("lame"), error = function(e) NULL)
	skip_if(!length(rd), "the help of the installed package is not available")
	# the names as the functions hold them: the vector they check `prior` against
	known = function(f) {
		out = NULL
		walk = function(e) {
			if (length(e) >= 3 && identical(e[[1]], as.name("<-")) && identical(e[[2]], as.name("known_prior"))) out <<- c(out, eval(e[[3]]))
			else for (i in seq_along(e)) if (is.call(e[[i]])) walk(e[[i]])
		}
		walk(body(f)); unique(out)
	}
	for (fn in c("ame", "lame")) {
		k = known(get(fn, asNamespace("lame"))); txt = paste(as.character(rd[[paste0(fn, ".Rd")]]), collapse = "")
		expect_gt(length(k), 10)
		named = vapply(k, function(x) grepl(paste0("\\\\item\\{[^}]*\\b", x, "\\b[^}]*\\}|\\\\code\\{(prior\\$)?", x, "\\}"), txt), TRUE)
		expect_identical(k[!named], character(0), info = fn)
	}
})
