#' Options for saving posterior samples during MCMC
#'
#' @param save_UV Logical; whether to save samples of U and V matrices (default FALSE)
#' @param save_ab Logical; whether to save samples of additive effects a and b (default FALSE).
#'   The stored draws of the effects and of the positions are in the reported form of a fit with
#'   \code{R > 0} ("Identifiability" in \code{\link{ame}}), the one \code{summary()} and the
#'   posterior means use
#' @param thin_UV Integer; \code{\link{ame}} keeps the positions of every
#'   \code{thin_UV}-th kept draw (default 10). \code{\link{lame}} stores the
#'   positions of every kept draw, in step with its coefficient draws.
#' @param thin_ab Integer; thinning interval for a/b samples (default 10)
#'
#' @return List of posterior saving options (class \code{c("lame_posterior_options", "lame_list")}, whose \code{$} matches names exactly), to be passed to the
#'   \code{posterior_opts} argument of \code{\link{ame}} or \code{\link{lame}}:
#'   \code{ame(Y, ..., posterior_opts = posterior_options(save_UV = TRUE))} or
#'   \code{lame(Y, ..., posterior_opts = posterior_options(save_UV = TRUE))}.
#'   With \code{save_UV = TRUE}, static fits store \code{U_samples} /
#'   \code{V_samples} (plus \code{G_samples} for bipartite fits) and
#'   \code{dynamic_uv} fits store the per-period trajectory in
#'   \code{U_draws} / \code{V_draws}; see \code{\link{latent_positions}} and
#'   \code{\link{as_draws}} for summarising them. With
#'   \code{save_ab = TRUE}, static effects use \code{a_samples} /
#'   \code{b_samples} (the same draws in both for a symmetric fit, which has
#'   one effect per actor); longitudinal dynamic effects use
#'   actor-by-period-by-draw arrays \code{a_draws} / \code{b_draws}. \code{thin_ab} is measured
#'   in retained coefficient draws; \code{thin_ab = 1} keeps them aligned.
#'
#' @examples
#' opts <- posterior_options(save_UV = TRUE, thin_UV = 5)
#' opts
#'
#' @author Cassy Dorff, Shahryar Minhas, Tosin Salau
#'
#' @export
posterior_options <- function(
	save_UV = FALSE,
	save_ab = FALSE,
	thin_UV = 10,
	thin_ab = 10
) {
	# argument checks (R/check_args.R)
	.chk_flag(save_UV)
	.chk_flag(save_ab)
	.chk_count(thin_UV, min = 1)
	.chk_count(thin_ab, min = 1)
	.lame_list_class(list(
		save_UV = save_UV,
		save_ab = save_ab,
		thin_UV = thin_UV,
		thin_ab = thin_ab
	), "lame_posterior_options")
}

# the one warning for a request that asks for more posterior draws than the fit stores
.warn_more_than_stored <- function(n_samples, n_saved) {
	cli::cli_warn(c(
		"Requested {.val {n_samples}} samples but only {.val {n_saved}} are stored.",
		"i" = "Returning all {.val {n_saved}} stored draws."
	))
}

# whether a fit carries latent positions (R > 0, both sides of a two-mode fit)
.fit_has_positions <- function(fit) {
	U <- fit[["U", exact = TRUE]] %||% fit[["U_samples", exact = TRUE]] %||% fit[["U_draws", exact = TRUE]]
	!is.null(U) && length(dim(U)) >= 2L && dim(U)[2L] > 0L
}

# a fit of rank 0, asked for or left after a one-sided two-mode rank dropped the product, stores no
# positions: U, V, L, G and what is derived from them leave the fit (reads give NULL, as on ame() and
# the fast routes); the product UVPM / ULUPM stays
.lame_drop_rank0_fields <- function(fit) {
	R_fit <- fit[["R", exact = TRUE]]
	R_pair <- c(fit[["R_row", exact = TRUE]], fit[["R_col", exact = TRUE]])
	rank0 <- isTRUE(R_fit == 0) || (length(R_pair) == 2L && any(R_pair == 0))
	if (!rank0) return(fit)
	slots <- c("U", "V", "L", "G", "U_sd", "V_sd", "U_samples", "V_samples", "G_samples", "latent_strength", "uv_positions")
	fit[intersect(slots, names(fit))] <- NULL
	fit
}

# whether a fit carries additive effects (rvar or cvar)
.fit_has_additive <- function(fit) !(identical(fit[["rvar", exact = TRUE]], FALSE) && identical(fit[["cvar", exact = TRUE]], FALSE))

# the refusal of a function that needs latent positions on a fit that has none
.refuse_no_positions <- function(action) {
	.lame_abort(
		c(
			"This fit has no latent positions to {action}: it was fitted with {.code R = 0}, or with a one-sided two-mode rank, which drops the multiplicative term.",
			"i" = "Refit with {.code R >= 1} (two-mode: {.code R_row >= 1} and {.code R_col >= 1})."
		),
		class = "lame_no_positions",
		call = NULL
	)
}

# the refusal of a function that replicates networks on a fit without the aligned joint draws
.refuse_no_joint_draws <- function(fn) {
	.lame_abort(
		c(
			"{.fn {fn}} replicates networks from aligned saved draws of the coefficients, additive effects and positions, and this fit does not carry them.",
			"i" = "Refit with {.code posterior_opts = posterior_options(save_ab = TRUE, save_UV = TRUE, thin_ab = 1, thin_UV = 1)}."
		),
		class = "lame_predictive_draws",
		call = NULL
	)
}

# period names of a panel fit, or NULL
.fit_period_names <- function(fit, n_time) {
	U <- fit[["U", exact = TRUE]]
	p <- if (length(dim(U)) == 3L) dimnames(U)[[3L]]
	if (is.null(p) && is.list(fit[["EZ", exact = TRUE]])) p <- names(fit[["EZ", exact = TRUE]])
	if (length(p) == n_time) p
}
