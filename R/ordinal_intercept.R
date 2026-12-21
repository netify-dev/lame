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

# the default intercept: an ordinal fit with explicit cutpoints has one, since its cutpoints are anchored
# at zero and the level of the latent scale is the intercept's; every other default is kept
.lame_ordinal_default_intercept <- function(intercept, family, ordinal_cutpoints) {
	if (.lame_ordinal_explicit(family, ordinal_cutpoints)) TRUE else intercept
}

.lame_ordinal_explicit <- function(family, ordinal_cutpoints) {
	length(family) == 1L && is.character(family) && family %in% c("ordinal", "ord") &&
		is.character(ordinal_cutpoints) && length(ordinal_cutpoints) >= 1L &&
		pmatch(ordinal_cutpoints[1L], c("data_induced", "explicit"), nomatch = 0L) == 2L
}

# dynamic_beta cannot name the intercept of an ordinal fit with data-induced cutpoints, which has none (see ?lame)
.lame_ordinal_dynamic_intercept_abort <- function(family) {
	.lame_abort(c(
		"{.arg dynamic_beta} cannot include the intercept for family {.val {family}}.",
		"i" = "An intercept is not identified for {.val {family}} (see ?lame).",
		"i" = "Drop {.val intercept} from {.arg dynamic_beta}."
	))
}
