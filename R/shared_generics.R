# generics lame shares by name with other packages, and the objects of lame that are not the fit of
# one network
#
# tidy() and glance() (generics, which broom re-exports), as_draws() (posterior), loo() and waic()
# (loo) are lame's own generics where lame is attached last. An object that is not a lame fit is passed
# on to the other package's generic, so that attaching lame takes nothing away from the objects of
# other packages; without that package it is refused by class. The default methods are registered
# under other names (.lame_*_default): a function named tidy.default in this namespace would be found
# by the other package's generic when it is called from here.

#' @noRd
.lame_generic_pass <- function(fn, pkg, x, ...) {
	# an object lame makes that has no method of this name (a summary, a bootstrap, a forecast score)
	made <- unique(getNamespaceInfo(asNamespace("lame"), "S3methods")[, 2L])
	if (any(class(x) %in% setdiff(made, c("default", "list")))) {
		.lame_abort(c(
			"{.fn {fn}} has no method for an object of class {.cls {class(x)[1L]}}.",
			"i" = "It works on a fit of {.fn ame} or {.fn lame}."
		), class = "lame_no_method", call = NULL)
	}
	if (.lame_has_pkg(pkg)) return(getExportedValue(pkg, fn)(x, ...))
	.lame_abort(c(
		"{.fn {fn}} has no method for an object of class {.cls {class(x)}}.",
		"i" = "The methods of {.pkg lame} take its fits; those for other objects come with the {.pkg {pkg}} package, which is not installed."
	), class = "lame_no_method", call = NULL)
}

# the default of a shared generic: hands the object to the generic `fn` of the package `pkg`
#' @noRd
.lame_passing_default <- function(fn, pkg) function(x, ...) .lame_generic_pass(fn, pkg, x, ...)

#' @rawNamespace S3method(tidy, default, .lame_tidy_default)
#' @noRd
.lame_tidy_default <- .lame_passing_default("tidy", "generics")

#' @rawNamespace S3method(glance, default, .lame_glance_default)
#' @noRd
.lame_glance_default <- .lame_passing_default("glance", "generics")

#' @rawNamespace S3method(as_draws, default, .lame_as_draws_default)
#' @noRd
.lame_as_draws_default <- .lame_passing_default("as_draws", "posterior")

#' @rawNamespace S3method(loo, default, .lame_loo_default)
#' @noRd
.lame_loo_default <- .lame_passing_default("loo", "loo")

#' @rawNamespace S3method(waic, default, .lame_waic_default)
#' @noRd
.lame_waic_default <- .lame_passing_default("waic", "loo")

# latent_positions() is lame's alone: anything but a fit is refused by class
#' @export
latent_positions.default <- function(object, ...) {
	.lame_refuse_dots(list(...), "latent_positions")
	.lame_abort(c(
		"{.fn latent_positions} takes a fit of {.fn ame} or {.fn lame}.",
		"x" = "This is an object of class {.cls {class(object)}}."
	), class = "lame_no_method", call = NULL)
}

# a method that refuses: an argument it does not take first, then the refusal `refuse(fn, ...)` of
# the generic `fn`; `first` is the name the generic gives its first argument
#' @noRd
.lame_refusing_method <- function(fn, refuse, ..., first = "object") {
	more <- list(...)
	method <- function(object, ...) {
		.lame_refuse_dots(list(...), fn)
		do.call(refuse, c(list(fn), more))
	}
	names(formals(method))[1L] <- first
	method
}

#' @rdname lame_multi_methods
#' @export
#' @exportS3Method posterior::as_draws
as_draws.lame_multi <- function(x, ...) {
	.lame_refuse_dots(list(...), "as_draws")
	# the joint draws of the shared coefficients, as coef(), vcov() and confint() read them
	B <- .lame_multi_draws(x)
	if (.lame_has_pkg("posterior")) return(posterior::as_draws_matrix(B))
	B
}

#' @rdname lame_multi_methods
#' @export
#' @exportS3Method loo::loo
loo.lame_multi <- function(x, ...) .lame_multi_per_panel("loo")

#' @rdname lame_multi_methods
#' @export
#' @exportS3Method loo::waic
waic.lame_multi <- function(x, ...) .lame_multi_per_panel("waic")

# what a bootstrap does not hold: the fit it was run on answers
#' @noRd
.lame_boot_without <- function(fn) {
	.lame_abort(c(
		"{.fn {fn}} is not defined for a {.cls boot_ame} object: it holds the replicates' summaries, not the point fit.",
		"i" = "Call {.fn {fn}} on the fit you bootstrapped (the object given to {.fn ame_als_bootstrap})."
	), class = c("lame_boot_no_fitted", "lame_no_method"), call = NULL)
}

#' @rdname boot_ame-no-fitted
#' @param x a \code{boot_ame} object.
#' @param nsim,seed not used.
#' @method predict boot_ame
#' @export
predict.boot_ame <- .lame_refusing_method("predict", .lame_boot_without)

#' @rdname boot_ame-no-fitted
#' @method simulate boot_ame
#' @export
simulate.boot_ame <- function(object, nsim = 1, seed = NULL, ...) {
	.lame_refuse_dots(list(...), "simulate")
	.lame_boot_without("simulate")
}

#' @rdname boot_ame-no-fitted
#' @method nobs boot_ame
#' @export
nobs.boot_ame <- .lame_refusing_method("nobs", .lame_boot_without)

#' @rdname boot_ame-no-fitted
#' @method logLik boot_ame
#' @export
logLik.boot_ame <- .lame_refusing_method("logLik", .lame_boot_without)

#' @rdname boot_ame-no-fitted
#' @export
#' @exportS3Method loo::loo
loo.boot_ame <- .lame_refusing_method("loo", .lame_boot_without, first = "x")

#' @rdname boot_ame-no-fitted
#' @export
#' @exportS3Method loo::waic
waic.boot_ame <- .lame_refusing_method("waic", .lame_boot_without, first = "x")

#' @rdname boot_ame-no-fitted
#' @export
latent_positions.boot_ame <- .lame_refusing_method("latent_positions", .lame_boot_without)

#' @rdname as_draws.ame
#' @method as_draws boot_ame
#' @export
#' @exportS3Method posterior::as_draws
as_draws.boot_ame <- function(x, ...) {
	.lame_refuse_dots(list(...), "as_draws")
	.ae_boot_draws(x)
}
