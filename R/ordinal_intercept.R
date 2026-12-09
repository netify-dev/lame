# an ordinal fit with data-induced cutpoints carries no intercept, as the cutpoints take its place:
# an intercept asked for is left out with a warning
.lame_ordinal_intercept <- function(intercept, family, ordinal_cutpoints) {
	ordinal <- length(family) == 1L && is.character(family) && family %in% c("ordinal", "ord")
	cuts <- pmatch(ordinal_cutpoints[1L], c("data_induced", "explicit"), nomatch = 0L)
	if (!isTRUE(intercept) || !ordinal || cuts != 1L) return(intercept)
	cli::cli_warn(
		c(
			"The intercept was left out of this ordinal fit.",
			"i" = "Its data-induced cutpoints set the level of the latent scale, so an intercept is not identified."
		),
		class = "lame_ordinal_intercept"
	)
	FALSE
}

# dynamic_beta cannot name the intercept of an ordinal fit, whatever `intercept` says (see ?lame)
.lame_ordinal_dynamic_intercept_abort <- function(family) {
	cli::cli_abort(c(
		"{.arg dynamic_beta} cannot include the intercept for family {.val {family}}.",
		"i" = "An intercept is not identified for {.val {family}} (see ?lame).",
		"i" = "Drop {.val intercept} from {.arg dynamic_beta}."
	))
}
