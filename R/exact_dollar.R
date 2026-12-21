# `$` on the objects the package returns matches names exactly: base `$` on a list completes a
# prefix (`fit$V` on a fit without `V` returns `fit$VC`, `fit$G` returns `fit$GOF`), which hands back
# the wrong field without a word. A name the object does not hold now reads as NULL, as `[[` does.
.lame_exact_dollar <- function(x, name) {
	.subset2(x, name, exact = TRUE)
}

# a list an exported function returns carries a class of its own and the class lame_list, whose `$`
# matches exactly (R112); a list that already has a class, a data frame or NULL is returned as it is
.lame_list_class <- function(x, cls) {
	if (!is.list(x) || is.object(x)) return(x)
	class(x) <- c(cls, "lame_list")
	x
}

#' @method $ ame
#' @export
`$.ame` <- .lame_exact_dollar

#' @method $ ame_als
#' @export
`$.ame_als` <- .lame_exact_dollar

#' @method $ lame_multi
#' @export
`$.lame_multi` <- .lame_exact_dollar

#' @method $ boot_ame
#' @export
`$.boot_ame` <- .lame_exact_dollar

#' @method $ summary.ame
#' @export
`$.summary.ame` <- .lame_exact_dollar

#' @method $ summary.lame
#' @export
`$.summary.lame` <- .lame_exact_dollar

#' @method $ summary.ame_als
#' @export
`$.summary.ame_als` <- .lame_exact_dollar

#' @method $ summary.lame_dynamic_als
#' @export
`$.summary.lame_dynamic_als` <- .lame_exact_dollar

#' @method $ summary.boot_ame
#' @export
`$.summary.boot_ame` <- .lame_exact_dollar

#' @method $ summary.lame_multi
#' @export
`$.summary.lame_multi` <- .lame_exact_dollar

#' @method $ ame.sim
#' @export
`$.ame.sim` <- .lame_exact_dollar

#' @method $ lame.sim
#' @export
`$.lame.sim` <- .lame_exact_dollar

#' @method $ lame_figure_pages
#' @export
`$.lame_figure_pages` <- .lame_exact_dollar

#' @method $ forecast_pit
#' @export
`$.forecast_pit` <- .lame_exact_dollar

#' @method $ gof_temporal
#' @export
`$.gof_temporal` <- .lame_exact_dollar

#' @method $ lfo_lame
#' @export
`$.lfo_lame` <- .lame_exact_dollar

#' @method $ lame_list
#' @export
`$.lame_list` <- .lame_exact_dollar

#' Print a list returned by a lame function
#' @param x a list of class \code{lame_list}.
#' @param digits passed to \code{print()}.
#' @param ... passed to \code{print()}.
#' @return \code{x}, invisibly.
#' @keywords internal
#' @method print lame_list
#' @export
print.lame_list <- function(x, digits = NULL, ...) {
	y <- x
	class(y) <- NULL
	print(y, digits = digits, ...)
	invisible(x)
}
