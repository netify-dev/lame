#' @importFrom grDevices devAskNewPage
#' @importFrom stats aggregate dnorm rWishart setNames
#' @importFrom utils head object.size
NULL

# methods for posterior, loo, generics and ggplot2 generics are registered by
# NAMESPACE when those packages load, so loading lame loads none of them
.onLoad <- function(libname, pkgname) {
	# exported autoplot is ggplot2's generic, bound lazily so loading lame
	# does not load ggplot2
	delayedAssign(
		"autoplot",
		ggplot2::autoplot,
		eval.env = baseenv(),
		assign.env = asNamespace(pkgname)
	)
	# `+` of a page list and a ggplot component dispatches to the page list's method (R 4.3 and later)
	if (exists("chooseOpsMethod", envir = baseenv(), inherits = FALSE)) {
		registerS3method("chooseOpsMethod", "lame_figure_pages", ".lame_pages_ops", envir = asNamespace(pkgname))
	}
}

# amen's method of `generic` for class "ame" when `x` is a fit made by amen (no lame metadata: no
# family, no mode) and amen is loaded with such a method, else NULL. amen and lame both register
# methods on class "ame" (amen: plot and summary); the package loaded last wins the S3 registry, so
# lame's methods hand an amen fit back to amen's
.lame_amen_method <- function(generic, x) {
	if (!is.list(x) || !is.null(.subset2(x, "family")) || !is.null(.subset2(x, "mode"))) return(NULL)
	if (!isNamespaceLoaded("amen")) return(NULL)
	get0(paste0(generic, ".ame"), envir = asNamespace("amen"), mode = "function", inherits = FALSE)
}

# warn at attach when amen is also loaded: both export ame()
.onAttach <- function(libname, pkgname) {
	if ("amen" %in% loadedNamespaces()) {
		packageStartupMessage(
			"`lame` and `amen` both export `ame()`. ",
			"Unqualified calls dispatch to whichever package was attached last. ",
			"Use `lame::ame(...)` or `amen::ame(...)` to be explicit. ",
			"See `?lame::ame` for migration notes from amen."
		)
	}
}
