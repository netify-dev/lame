# TRUE when any element of the list `xs` is NULL
#' @noRd
.support_any_null <- function(xs) any(vapply(xs, is.null, logical(1)))

# pool the fields `nms` of a list of chains into `combined` with `bind`, applied to the chains'
# values of one field; a field some chain lacks is dropped
#' @noRd
.support_pool_fields <- function(combined, chain_list, nms, bind) {
	for (nm in nms) {
		xs <- lapply(chain_list, `[[`, nm)
		combined[[nm]] <- if (.support_any_null(xs)) NULL else bind(xs)
	}
	combined
}
