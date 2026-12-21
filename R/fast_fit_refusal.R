# one refusal for every function that reads the posterior draws of a sampler
# fit: a fast fit (method = "als") stores estimates and standard errors, no draws

.fast_fit_classes <- c("ame_als", "lame_als", "lame_dynamic_als")

# TRUE for a fast fit, and for a plain list (chains, fits) that holds one
.is_fast_fit <- function(x) {
	if (inherits(x, .fast_fit_classes)) return(TRUE)
	is.list(x) && !is.object(x) && length(x) > 0L &&
		any(vapply(x, inherits, logical(1), what = .fast_fit_classes))
}

# stops a sampler-only function `fn` called on a fast fit; `instead` names the
# call that answers the same question on a fast fit
.refuse_fast_fit <- function(fit, fn, instead) {
	# anything that is not a result of the package is refused by what it is, before it is read
	if (!is.list(fit) || is.data.frame(fit)) {
		arg <- deparse(substitute(fit))
		what <- if (grepl("list", arg, fixed = TRUE)) "a list of fits of {.fn ame} or {.fn lame}" else "a fit of {.fn ame} or {.fn lame}"
		.chk_fail(arg, what, fit, parent.frame(), class = "lame_not_a_fit")
	}
	if (!.is_fast_fit(fit)) return(invisible(NULL))
	.lame_abort(
		c(
			"{.fn {fn}} works on the posterior draws of a sampler fit; this is a fast fit, which has none.",
			"i" = instead
		),
		class = "lame_fast_fit_refused",
		call = sys.call(-1L)
	)
}

# help: each function's page says that it refuses a fast fit and what to use

#' @name lfo
#' @rdname lfo
#' @section Fast fits:
#' A fast fit (\code{method = "als"}) stores estimates and standard errors but no
#' posterior draws, so \code{lfo()} stops on it with an error of class
#' \code{"lame_fast_fit_refused"}: \code{evaluate_heldout()} scores held-out cells of a fast fit; refit with \code{method = "mcmc"} for the
#' draws this function reads.
NULL

#' @name forecast_pit
#' @rdname forecast_pit
#' @section Fast fits:
#' A fast fit (\code{method = "als"}) stores estimates and standard errors but no
#' posterior draws, so \code{forecast_pit()} stops on it with an error of class
#' \code{"lame_fast_fit_refused"}: a fast fit makes no forecasts; refit with \code{method = "mcmc"} for the
#' draws this function reads.
NULL

#' @name trace_plot
#' @rdname trace_plot
#' @section Fast fits:
#' A fast fit (\code{method = "als"}) stores estimates and standard errors but no
#' posterior draws, so \code{trace_plot()} stops on it with an error of class
#' \code{"lame_fast_fit_refused"}: \code{plot()} draws the convergence path of a fast fit and \code{summary()} reports its estimates; refit with \code{method = "mcmc"} for the
#' draws this function reads.
NULL

#' @name detect_change_point
#' @rdname detect_change_point
#' @section Fast fits:
#' A fast fit (\code{method = "als"}) stores estimates and standard errors but no
#' posterior draws, so \code{detect_change_point()} stops on it with an error of class
#' \code{"lame_fast_fit_refused"}: \code{coef()} gives the coefficient paths of a fast fit; refit with \code{method = "mcmc"} for the
#' draws this function reads.
NULL

#' @name read_log_lik
#' @rdname read_log_lik
#' @section Fast fits:
#' A fast fit (\code{method = "als"}) stores estimates and standard errors but no
#' posterior draws, so \code{read_log_lik()} stops on it with an error of class
#' \code{"lame_fast_fit_refused"}: a fast fit has no draws of the log-likelihood; refit with \code{method = "mcmc"} for the
#' draws this function reads.
NULL

#' @name snap_index_summary
#' @rdname snap_index_summary
#' @section Fast fits:
#' A fast fit (\code{method = "als"}) stores estimates and standard errors but no
#' posterior draws, so \code{snap_index_summary()} stops on it with an error of class
#' \code{"lame_fast_fit_refused"}: \code{latent_positions()} gives the positions of a fast fit; refit with \code{method = "mcmc"} for the
#' draws this function reads.
NULL

#' @name snap_category_summary
#' @rdname snap_category_summary
#' @section Fast fits:
#' A fast fit (\code{method = "als"}) stores estimates and standard errors but no
#' posterior draws, so \code{snap_category_summary()} stops on it with an error of class
#' \code{"lame_fast_fit_refused"}: \code{latent_positions()} gives the positions of a fast fit; refit with \code{method = "mcmc"} for the
#' draws this function reads.
NULL

#' @name snap_rank_summary
#' @rdname snap_rank_summary
#' @section Fast fits:
#' A fast fit (\code{method = "als"}) stores estimates and standard errors but no
#' posterior draws, so \code{snap_rank_summary()} stops on it with an error of class
#' \code{"lame_fast_fit_refused"}: \code{latent_positions()} gives the positions of a fast fit; refit with \code{method = "mcmc"} for the
#' draws this function reads.
NULL

#' @name lame_resume
#' @rdname lame_resume
#' @section Fast fits:
#' A fast fit (\code{method = "als"}) stores estimates and standard errors but no
#' posterior draws, so \code{lame_resume()} stops on it with an error of class
#' \code{"lame_fast_fit_refused"}: a fast fit is not a chain to continue; \code{update()} refits it; refit with \code{method = "mcmc"} for the
#' draws this function reads.
NULL

#' @name compute_mcmc_diagnostics
#' @rdname compute_mcmc_diagnostics
#' @section Fast fits:
#' A fast fit (\code{method = "als"}) stores estimates and standard errors but no
#' posterior draws, so \code{compute_mcmc_diagnostics()} stops on it with an error of class
#' \code{"lame_fast_fit_refused"}: \code{summary()} reports the estimates and standard errors of a fast fit; refit with \code{method = "mcmc"} for the
#' draws this function reads.
NULL

#' @name combine_ame_chains
#' @rdname combine_ame_chains
#' @section Fast fits:
#' A fast fit (\code{method = "als"}) stores estimates and standard errors but no
#' posterior draws, so \code{combine_ame_chains()} stops on it with an error of class
#' \code{"lame_fast_fit_refused"}: \code{summary()} reports a fast fit; refit with \code{method = "mcmc"} for the
#' draws this function reads.
NULL
