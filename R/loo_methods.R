# loo and waic methods for ame and lame fits, built on the per-iteration
# log_lik matrix stored with save_log_lik = TRUE

#' Read the per-iteration log-lik matrix back from on-disk chunks
#'
#' For \code{lame} fits run with \code{save_log_lik = "chunked"}, the per-iteration
#' pointwise log-likelihood lives in per-column-chunk binary files instead
#' of \code{fit$log_lik}. This helper reconstitutes the
#' \code{[n_stored, n_obs]} matrix in memory by issuing one \code{readBin}
#' per chunk. \code{loo.lame()} / \code{waic.lame()} call this transparently.
#'
#' @param x A fitted \code{ame}/\code{lame} object with \code{$log_lik}
#'   (fit with \code{save_log_lik = TRUE}) or, for a \code{lame} fit,
#'   \code{$log_lik_chunks} (fit with \code{save_log_lik = "chunked"}).
#' @return The full \code{[n_stored, n_obs]} double matrix.
#' @examples
#' set.seed(1)
#' n <- 12
#' Y <- matrix(rnorm(n * n), n, n); diag(Y) <- NA
#' # chains = 1 keeps the example short; the default runs two chains and compares them
#' fit <- ame(Y, R = 1, nscan = 20, burn = 5, odens = 1,
#'            save_log_lik = TRUE, verbose = FALSE, chains = 1)
#' ll <- read_log_lik(fit)
#' dim(ll)
#' @export
read_log_lik <- function(x) {
	.refuse_fast_fit(x, "read_log_lik", "Refit with {.code method = \"mcmc\"} and {.code save_log_lik = TRUE} for draws of the log-likelihood.")
	ll_mat <- x[["log_lik"]]
	if (!is.null(ll_mat)) return(ll_mat)
	meta <- x[["log_lik_chunks"]]
	if (is.null(meta)) {
		.lame_abort(c(
			"No log-likelihood stored on the fit object.",
			"i" = "Refit with {.code save_log_lik = TRUE} (or, for {.fn lame}, {.code save_log_lik = \"chunked\"})."
		))
	}
	# a pooled fit holds one record per chain, and its rows follow the pooled draws
	if (!is.null(meta$chains)) return(do.call(rbind, lapply(meta$chains, .lame_read_log_lik_chunks)))
	.lame_read_log_lik_chunks(meta)
}

# the checksums of the chunk files of one chain, kept by the fit that wrote them; NULL when a file
# cannot be read
.lame_log_lik_md5 <- function(files) {
	md5 <- tryCatch(unname(tools::md5sum(files)), error = .lame_halt_through(function(e) NULL))
	if (!is.null(md5) && !anyNA(md5)) md5
}

# the [n_stored, n_obs] matrix of one chain's chunk files
.lame_read_log_lik_chunks <- function(meta) {
	# files that no longer hold what the fit wrote (a fit of an earlier version carries no checksum)
	if (!is.null(meta$md5) && all(file.exists(meta$files)) && !identical(.lame_log_lik_md5(meta$files), meta$md5)) {
		.lame_abort(c(
			"The log-likelihood files in {.path {dirname(meta$files[1L])}} no longer hold the values of this fit.",
			"i" = "A later run wrote to the same {.arg log_lik_path}; give each fit its own directory, and refit for the values of this one."
		), class = "lame_log_lik_overwritten", call = NULL)
	}
	out <- matrix(NA_real_, nrow = meta$n_stored, ncol = meta$n_obs_total)
	for (cc in seq_len(meta$n_chunks)) {
		f <- meta$files[cc]
		if (!file.exists(f)) {
			.lame_abort(c(
				"Log-lik chunk file {.file {f}} not found.",
				"i" = "The chunks are files of the fit: a session's temporary directory is gone with the session. Refit with {.arg log_lik_path} set to a directory that stays."
			), class = "lame_log_lik_missing", call = NULL)
		}
		w <- meta$chunk_ends[cc] - meta$chunk_starts[cc] + 1L
		if (file.size(f) < 8 * meta$n_stored * w) {
			.lame_abort(c(
				"Log-lik chunk file {.file {f}} holds fewer draws than the fit ({meta$n_stored}).",
				"i" = "A later run wrote to the same {.arg log_lik_path}; give each fit its own directory."
			))
		}
		vals <- readBin(f, what = numeric(), n = meta$n_stored * w, size = 8L)
		# chunks were written one iteration row at a time, so the on-disk
		# layout is row-major [n_stored, w]
		out[, meta$chunk_starts[cc]:meta$chunk_ends[cc]] <- matrix(
			vals,
			nrow = meta$n_stored,
			ncol = w,
			byrow = TRUE
		)
	}
	out
}

# the stored log-likelihood matrix of a fit for loo::loo() and loo::waic(): refused with `no_log_lik`
# when the fit keeps none (its template may name the fitting function as `fitter`), and when the loo
# package cannot be loaded (.lame_need_pkg); the observed-likelihood contract is checked first
.lame_loo_log_lik <- function(x, no_log_lik) {
	# [[ avoids partial matching of $log_lik to $log_lik_method
	ll_mat <- x[["log_lik"]]
	ll_chunks <- x[["log_lik_chunks"]]
	if (is.null(ll_mat) && is.null(ll_chunks)) {
		fitter <- if (inherits(x, "lame")) "lame" else "ame"
		.lame_abort(no_log_lik)
	}
	.lame_require_loo_contract(x)
	.lame_need_pkg("loo", "for loo() and waic()")
	if (!is.null(ll_mat)) ll_mat else read_log_lik(x)
}

#' Approximate leave-one-out cross-validation for AME / LAME fits
#'
#' S3 method for \code{\link[loo]{loo}} that uses the per-iteration
#' pointwise log-likelihood stored on the fit object (\code{fit$log_lik}) when
#' the model was fit with \code{save_log_lik = TRUE}. Returns the standard
#' \code{loo} object with Pareto-k diagnostics.
#'
#' \strong{Observed likelihood factors.} LOO and WAIC require a current
#' \code{fit$log_lik_contract} verifying observed-data conditional likelihood
#' factors. Latent augmented scores, approximate rank/cap diagnostics and
#' legacy fits without this contract are rejected. Directed cell marginals
#' do not factorize under nonzero or estimated residual dyad correlation;
#' joint dyad factors would be needed. Symmetric fits store each unordered
#' dyad once. Correct marginal predictive scores remain useful and readable
#' through \code{read_log_lik()} even when LOO or WAIC is unavailable.
#'
#' \strong{Chunked log-lik portability.} When a \code{lame} fit is run with
#' \code{save_log_lik = "chunked"}, the on-disk chunk files default to
#' \code{tempdir()}, which is cleared at the end of the R session.
#' If you intend to \code{saveRDS()} the fit and reload it in a fresh
#' session, supply an explicit persistent \code{log_lik_path} (e.g.
#' \code{"./loglik_chunks"}) so the chunks survive the round trip.
#'
#' @param x A fitted \code{ame} or \code{lame} object that has \code{$log_lik}.
#' @param ... Additional arguments forwarded to \code{loo::loo.matrix} (e.g.
#'   \code{cores}, \code{r_eff}).
#'
#' @return A \code{loo} object.
#'
#' @examples
#' \donttest{
#' data(YX_nrm)
#' # the first 40 actors and one chain keep the example short; the default runs
#' # two chains and compares them
#' keep <- 1:40
#' fit <- ame(YX_nrm$Y[keep, keep], Xdyad = YX_nrm$X[keep, keep, ], R = 0,
#'            dcor = FALSE, nscan = 1000, burn = 200, odens = 1,
#'            save_log_lik = TRUE, verbose = FALSE, chains = 1)
#' if (requireNamespace("loo", quietly = TRUE)) {
#'   loo_res <- loo::loo(fit)
#'   print(loo_res)
#' }
#' }
#'
#' @method loo ame
#' @export
#' @exportS3Method loo::loo
loo.ame <- function(x, ...) {
	.lame_require_draws(x, "loo")
	ll <- .lame_loo_log_lik(
		x,
		no_log_lik = c(
			"No log-likelihood stored on the fit object.",
			"i" = "Refit with {.code save_log_lik = TRUE} to enable {.fn loo::loo}.",
			"i" = "Example: {.code {fitter}(..., save_log_lik = TRUE)}."
		)
	)
	loo::loo(ll, ...)
}

#' @rdname loo.ame
#' @method loo lame
#' @export
#' @exportS3Method loo::loo
loo.lame <- function(x, ...) {
	.lame_require_draws(x, "loo")
	loo.ame(x, ...)
}

#' WAIC for AME / LAME fits
#'
#' S3 method for \code{\link[loo]{waic}} that uses the stored \code{fit$log_lik}.
#'
#' @param x A fitted \code{ame} or \code{lame} object with \code{$log_lik}.
#' @param ... Additional arguments forwarded to \code{loo::waic.matrix}.
#'
#' @return A \code{waic} object.
#'
#' @method waic ame
#' @export
#' @exportS3Method loo::waic
waic.ame <- function(x, ...) {
	.lame_require_draws(x, "waic")
	ll <- .lame_loo_log_lik(
		x,
		no_log_lik = c(
			"No log-likelihood stored on the fit object.",
			"i" = "Refit with {.code save_log_lik = TRUE} to enable {.fn loo::waic}."
		)
	)
	loo::waic(ll, ...)
}

#' @rdname waic.ame
#' @method waic lame
#' @export
#' @exportS3Method loo::waic
waic.lame <- function(x, ...) {
	.lame_require_draws(x, "waic")
	waic.ame(x, ...)
}

# ame_als fits are point estimates with no per-iteration log-likelihood, so
# loo and waic abort

#' @rdname loo.ame
#' @method loo ame_als
#' @export
#' @exportS3Method loo::loo
loo.ame_als <- function(x, ...) {
	.lame_refuse_dots(list(...), "loo")
	.lame_abort(c(
		"{.fn loo::loo} is not available for {.cls ame_als} fits.",
		"i" = "ALS fits have no per-iteration log-likelihood.",
		"i" = "For LOO / WAIC, refit with {.code method = \"mcmc\"} and {.code save_log_lik = TRUE}."
	))
}

#' @rdname waic.ame
#' @method waic ame_als
#' @export
#' @exportS3Method loo::waic
waic.ame_als <- function(x, ...) {
	.lame_refuse_dots(list(...), "waic")
	.lame_abort(c(
		"{.fn loo::waic} is not available for {.cls ame_als} fits.",
		"i" = "ALS fits have no per-iteration log-likelihood.",
		"i" = "For LOO / WAIC, refit with {.code method = \"mcmc\"} and {.code save_log_lik = TRUE}."
	))
}

#' Generic dispatcher for loo / waic on ame / lame fits
#'
#' Lightweight S3 generics so calls of the form \code{loo(fit)} dispatch
#' through R's S3 system even when the \pkg{loo} package is not loaded.
#' When \pkg{loo} \emph{is} loaded, its generic resolves first; this
#' fallback only fires for bare-namespace use.
#'
#' @param x a fitted \code{ame} or \code{lame} object with \code{$log_lik}.
#' @param ... passed to the relevant method.
#' @return A \code{loo} / \code{waic} object.
#' @examples
#' \donttest{
#' set.seed(1)
#' n <- 12
#' Y <- matrix(rnorm(n * n), n, n); diag(Y) <- NA
#' # a model without actor effects; chains = 1 keeps the example short
#' fit <- ame(Y, R = 0, rvar = FALSE, cvar = FALSE, dcor = FALSE,
#'            nscan = 200, burn = 20, odens = 1,
#'            save_log_lik = TRUE, verbose = FALSE, chains = 1)
#' if (requireNamespace("loo", quietly = TRUE)) {
#'   print(loo(fit))
#'   print(waic(fit))
#' }
#' }
#' @export
loo <- function(x, ...) UseMethod("loo")

#' @rdname loo
#' @export
waic <- function(x, ...) UseMethod("waic")
