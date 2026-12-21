# independently seeded chains per fit (seed + 1000 * (k - 1)) and the between-chain gate:
# every chain is extended from its final state while one drifts or a monitored split
# R-hat exceeds its threshold, up to prior$chain_extensions extensions

# smallest split R-hat the gate flags; a series is flagged only above its noise bound as well
.lame_chain_rhat_max <- 1.05
# family-wise false-alarm level per fit of each check (drift, R-hat) on settled chains
.lame_chain_alpha <- 0.01
# chains are compared on a series only when its threshold flags chains this many posterior sds
# apart with at least this probability
.lame_chain_detect_sd <- 1
.lame_chain_detect_power <- 0.95
# an extension for series short of effective draws runs long enough to hold a quarter more than they
# need, up to this many times nscan
.lame_chain_ess_margin <- 1.25
.lame_chain_nscan_max <- 4
# stored draws per chain the gate needs (as for the drift check)
.lame_chain_gate_min_draws <- 60L

# number of chains when the user does not say: options(lame.chains), else 2
.lame_chains_default <- function() getOption("lame.chains", 2L)

#' @noRd
.lame_chains_check <- function(chains) {
	if (!is.numeric(chains) || length(chains) != 1L || !is.finite(chains) || chains < 1 || chains != floor(chains)) {
		.lame_abort("{.arg chains} must be a whole number of at least 1.", class = "lame_chains_arg")
	}
	as.integer(chains)
}

# the path of chain k when a single path was given: file_chain<k>.ext
.lame_chain_path <- function(path, k) .lame_path_tag(path, paste0("_chain", k))

# a path with `tag` before its extension, at its end when it has none
.lame_path_tag <- function(path, tag) {
	if (is.null(path)) return(NULL)
	if (grepl("\\.[^./\\\\]+$", path)) sub(
		"(\\.[^./\\\\]+)$",
		paste0(tag, "\\1"),
		path
	) else paste0(path, tag)
}

# whether a path given for a file names a directory: one that is there, or a path that ends in a separator
.lame_names_directory <- function(path) dir.exists(path.expand(path)) || grepl("[/\\\\]$", path)

# the operating system, as a function so tests can stand in for Windows
.lame_chains_os <- function() .Platform$OS.type

# the number of cores for the chains: the argument, else options(lame.cores), else all but one,
# within .ame_core_cores_cap(); one on windows and in a forked process outside the package's chains
.lame_chains_cores <- function(cores, chains) {
	if (is.null(cores)) cores <- getOption("lame.cores", NULL)
	if (is.null(cores)) cores <- max(1L, parallel::detectCores(logical = TRUE) - 1L)
	if (!is.numeric(cores) || length(cores) != 1L || !is.finite(cores) || cores < 1) {
		.lame_abort("{.arg cores} must be a whole number of at least 1.", class = "lame_chains_arg")
	}
	if (identical(.lame_chains_os(), "windows")) return(1L)
	if (ae_forked_child_cpp() && max(1L, as.integer(.ame_core_env$chains_running)) == 1L) return(1L)
	as.integer(min(chains, cores, .ame_core_cores_cap()))
}

# run `fn(j)` for j in seq_len(n) on `cores` forked workers (sequentially for one)
.lame_chains_map <- function(n, fn, cores) {
	if (cores > 1L && n > 1L) {
		# the chains running at once share the cores with the threads of each chain's sweep
		was <- .ame_core_env$chains_running
		.ame_core_env$chains_running <- as.integer(min(n, cores))
		on.exit(.ame_core_env$chains_running <- was, add = TRUE)
		# an interrupt reaches the session while it waits for the forked chains, which mclapply() then stops:
		# the run ends as a chain of its own does (.ame_core_sample)
		# a forked chain watches its parent: once the parent is gone (killed) the sampling stops at its next
		# check and the chain ends itself (its return path would wait for a signal of the parent for ever)
		forked_fn <- function(j) {
			.lame_watch_parent()
			out <- fn(j)
			if (.lame_is_orphan()) tools::pskill(Sys.getpid(), tools::SIGKILL)
			out
		}
		out <- tryCatch(
			parallel::mclapply(seq_len(n), forked_fn, mc.cores = cores, mc.preschedule = FALSE, mc.set.seed = FALSE),
			interrupt = function(c) .lame_abort("Sampling interrupted by the user.", class = "lame_interrupted")
		)
		bad <- vapply(out, inherits, logical(1), "try-error")
		if (any(bad)) .lame_abort(
			c("A chain worker stopped.", "i" = "{as.character(out[[which(bad)[1L]]])}"),
			class = "lame_chains_worker"
		)
		# a chain whose worker did not deliver its result runs here
		.ame_core_env$chains_running <- was
		for (j in which(vapply(out, is.null, logical(1)))) out[j] <- list(fn(j))
		out
	} else lapply(seq_len(n), fn)
}

# one chain call; its warnings and messages are kept for the parent to re-signal,
# and a chain that stops comes back as its condition
.lame_chain_worker <- function(fun, args) {
	out <- .lame_collect_conditions(do.call(fun, args), function(e) .lame_condition_text(e))
	list(res = out$value, conds = out$conds)
}

# the value of `expr`, evaluated here, with the warnings and messages it raised, each muffled and kept
# as its text (.lame_condition_text); an error it raises gives the value on_error(e)
.lame_collect_conditions <- function(expr, on_error) {
	conds <- list()
	value <- withCallingHandlers(
		tryCatch(expr, error = on_error),
		warning = function(w) {
			conds[[length(conds) + 1L]] <<- .lame_condition_text(w)
			invokeRestart("muffleWarning")
		},
		message = function(m) {
			conds[[length(conds) + 1L]] <<- .lame_condition_text(m)
			invokeRestart("muffleMessage")
		}
	)
	list(value = value, conds = conds)
}

# a condition whose message holds its whole text, read where it is caught, so another process
# reads the same text whatever namespaces it has loaded
.lame_condition_text <- function(cnd) {
	# the cause of an error travels with it, read the same way; the text of `cnd` is its own alone, so
	# the cause is not said twice
	parent <- cnd[["parent"]]
	cnd$parent <- NULL
	cnd$message <- conditionMessage(cnd)
	cnd[intersect(names(cnd), c("body", "footer", "use_cli_format"))] <- NULL
	if (inherits(parent, "condition")) cnd$parent <- .lame_condition_text(parent)
	cnd
}

# re-signal the warnings and messages of the chains, each distinct one once
.lame_chains_resignal <- function(rs, seen) {
	# the failed calls of custom_gof are counted over the chains of this round, whose draws the fit
	# holds, and said once for the fit that is returned (.lame_chains_custom_gof)
	seen$custom_gof <- list()
	for (r in rs) for (cnd in r$conds) {
		# a chain that stored no draw is reported once the fit is whole (.lame_chains_no_draws)
		if (inherits(cnd, "lame_no_draws")) { seen$no_draws <- cnd; next }
		if (inherits(cnd, "lame_custom_gof_failed")) { seen$custom_gof <- c(seen$custom_gof, list(cnd)); next }
		key <- paste(class(cnd)[1L], conditionMessage(cnd))
		if (key %in% seen$keys) next
		seen$keys <- c(seen$keys, key)
		# said once per session: a forked chain marked it in its own process only
		if (inherits(cnd, "lame_family_alias")) .lame_state$family_alias_msg_shown <- TRUE
		if (inherits(cnd, "warning")) warning(cnd) else .lame_message_resignal(cnd)
	}
	invisible(seen)
}

# the failed calls of custom_gof in the chains of the returned fit: one warning with their total and
# the first chain's first error
.lame_chains_custom_gof <- function(seen) {
	cnds <- seen$custom_gof
	if (!length(cnds)) return(invisible())
	count <- sum(vapply(cnds, function(cnd) as.integer(cnd$count), integer(1)))
	.custom_gof_failed_warn(count, cnds[[1L]]$first_msg, cnds[[1L]]$where)
}

# the chains of the returned fit that stored no draw: every chain gives the chain's own warning
# (class lame_no_draws); some of them are named, and the fit holds the draws of the others
.lame_chains_no_draws <- function(fits, seen) {
	none <- vapply(fits, .lame_has_no_draws, logical(1))
	if (!any(none)) return(invisible())
	if (all(none)) {
		if (!is.null(seen$no_draws)) warning(seen$no_draws)
		return(invisible())
	}
	lab <- function(k) paste0(if (length(k) > 1L) "chains " else "chain ", paste(k, collapse = ", "))
	without <- lab(which(none)); with <- lab(which(!none))
	cli::cli_warn(
		c(
			"{.arg max_seconds} elapsed before {without} stored a draw; the fit holds the draws of {with}.",
			"i" = "Continue the chains with {.code lame_resume(fit, nscan_more = N, max_seconds = Inf)}, or refit with a larger {.arg max_seconds}."
		),
		class = "lame_chain_no_draws"
	)
}

# signal a kept message and show it with a closing line break
.lame_message_resignal <- function(cnd) {
	withRestarts(
		{
			signalCondition(cnd)
			cli::cat_line(sub("\n$", "", conditionMessage(cnd)), file = stderr())
		},
		muffleMessage = function() NULL
	)
	invisible(NULL)
}

# the monitored series of one chain, a matrix of stored draws by series
.lame_gate_series <- function(fit) {
	hidden <- .support_monitor_hidden(fit)
	coef_reason <- .lame_ab_coef_reason(fit)
	cols <- list()
	B <- fit$BETA
	if (!is.null(B) && length(B) > 0L) {
		nm <- dimnames(B)[[2L]] %||% paste0("beta", seq_len(dim(B)[2L]))
		keep <- which(!nm %in% .lame_ab_coef_hidden_rows(coef_reason, nm))
		if (length(dim(B)) == 3L) {
			per <- dimnames(B)[[3L]] %||% paste0("p", seq_len(dim(B)[3L]))
			# a static coefficient of a fit with dynamic blocks is the same in every period: monitor it once
			for (j in keep) {
				if (length(fit$beta_dynamic_mask) == dim(B)[2L] && !isTRUE(fit$beta_dynamic_mask[j])) {
					cols[[nm[j]]] <- B[, j, 1L]
				} else {
					for (t in seq_len(dim(B)[3L])) cols[[paste0(nm[j], "[", per[t], "]")]] <- B[, j, t]
				}
			}
		} else for (j in keep) cols[[nm[j]]] <- B[, j]
	}
	cols <- .support_monitor_scalars(cols, fit, c("va", "vb", "cab", "ve", "rho"), hidden)
	for (v in c("RHO_BETA", "SIGMA_BETA", "MU_BETA", "RHO", "VE")) {
		# skip blocks whose persistence is 1 by construction (rw1, rw2, matern32)
		M <- if (identical(v, "RHO_BETA")) .lame_rho_beta_ar1(fit) else fit[[v]]
		if (is.numeric(M) && length(M) > 1L) {
			M <- as.matrix(M)
			nmv <- colnames(M) %||% if (ncol(M) > 1L) paste0("g", seq_len(ncol(M))) else ""
			# a period with no data (dynamic_rho) has no draws to monitor
			for (j in seq_len(ncol(M))) {
				if (all(is.na(M[, j]))) next
				cols[[if (nzchar(nmv[j])) paste0(tolower(v), "[", nmv[j], "]") else tolower(v)]] <- M[, j]
			}
		}
	}
	S <- fit$chain_summary
	if (is.matrix(S)) for (j in seq_len(ncol(S))) cols[[colnames(S)[j]]] <- S[, j]
	if (length(cols) == 0L) return(NULL)
	n <- min(lengths(cols))
	out <- do.call(cbind, lapply(cols, function(x) as.numeric(x)[seq_len(n)]))
	out
}

# split rank-normalised R-hat of every monitored series across chains with the gate's verdict on it
# (see .lame_gate_verdict); empty when the runs are too short
.lame_gate_table <- function(fits, alpha = .lame_chain_alpha) {
	empty <- data.frame(
		parameter = character(0),
		rhat = numeric(0),
		ess = numeric(0),
		ess_chain = numeric(0),
		threshold = numeric(0),
		informative = logical(0),
		ess_needed = numeric(0),
		stringsAsFactors = FALSE
	)
	if (length(fits) < 2L) return(empty)
	ser <- lapply(fits, .lame_gate_series)
	if (.support_any_null(ser)) return(empty)
	n <- min(vapply(ser, nrow, integer(1)))
	if (n < .lame_chain_gate_min_draws) return(empty)
	common <- Reduce(intersect, lapply(ser, colnames))
	if (length(common) == 0L) return(empty)
	parts <- vapply(
		common,
		function(v) .lame_rhat_parts(vapply(ser, function(m) m[seq_len(n), v], numeric(n))),
		numeric(5)
	)
	cbind(data.frame(parameter = common, stringsAsFactors = FALSE), .lame_gate_verdict(parts, alpha))
}

# the gate's verdict on the series of `parts` (columns from .lame_rhat_parts). The threshold is 1.05
# or the R-hat settled chains exceed with probability a, whichever is larger, with a the Sidak level
# of the bulk and tail R-hat of every compared series at the family-wise level alpha. The chains can
# be compared on a series when that threshold flags chains .lame_chain_detect_sd posterior sds apart
# with probability .lame_chain_detect_power, which takes ess_needed effective draws per split chain
# (pooled over the chains). A series passes when it can be compared and its R-hat is at most its
# threshold; chains constant at one value pass and chains constant at different values (R-hat Inf)
# fail
.lame_gate_verdict <- function(parts, alpha = .lame_chain_alpha) {
	rhat <- unname(parts["rhat", ])
	ok <- is.finite(rhat)
	a <- 1 - (1 - alpha)^(1 / max(1, 2 * sum(ok)))
	n <- unname(parts["n", ok])
	k <- unname(parts["chains", ok])
	e <- unname(parts["ess", ok])
	out <- data.frame(
		rhat = rhat,
		ess = unname(parts["ess", ]),
		ess_chain = unname(parts["ess_chain", ]),
		threshold = NA_real_,
		informative = ifelse(is.infinite(rhat), TRUE, NA),
		ess_needed = NA_real_
	)
	if (!any(ok)) return(out)
	out$threshold[ok] <- pmax(.lame_chain_rhat_max, .lame_rhat_bound(a, n, k, e))
	out$ess_needed[ok] <- .lame_rhat_ess_needed(a, n, k)
	out$informative[ok] <- e >= out$ess_needed[ok]
	out
}

# the R-hat every reported surface uses, so summary() and compute_mcmc_diagnostics() match
# fit$rhat; NA under 8 draws per chain, for non-finite series and for
# chains constant at one value, Inf for chains constant at different values
.lame_rhat_chains <- function(x) {
	x <- as.matrix(x)
	if (nrow(x) < 8L || ncol(x) < 2L || !all(is.finite(x))) return(NA_real_)
	tol <- 1e-10 * max(1, max(abs(x)))
	if (all(apply(x, 2L, stats::sd) < tol)) return(if (diff(range(x)) > tol) Inf else NA_real_)
	.lame_rhat(x)
}
# split rank-normalised R-hat (Vehtari et al. 2021) of a draws-by-chains matrix: the larger
# of the bulk and folded (tail) values, as posterior::rhat() reports it
.lame_rhat <- function(x) {
	x <- as.matrix(x)
	half <- nrow(x) %/% 2L
	if (half < 4L) return(NA_real_)
	split <- cbind(x[seq_len(half), , drop = FALSE], x[nrow(x) - half + seq_len(half), , drop = FALSE])
	basic <- function(m) {
		n <- nrow(m)
		w <- mean(apply(m, 2L, stats::var))
		b <- n * stats::var(colMeans(m))
		if (!is.finite(w) || w <= 0) return(NA_real_)
		sqrt(((n - 1) / n * w + b / n) / w)
	}
	bulk <- basic(.lame_rank_z(split))
	tail <- basic(.lame_rank_z(abs(split - stats::median(split))))
	max(bulk, tail, na.rm = TRUE)
}

# normal scores of the pooled ranks of a matrix, keeping its shape
.lame_rank_z <- function(m) {
	r <- rank(m, ties.method = "average")
	matrix(stats::qnorm((r - 3 / 8) / (length(m) + 1 / 4)), nrow(m), ncol(m))
}

# effective draws per split chain of a draws-by-chains matrix, pooled over the chains and of the chain
# with the fewest, from the autocorrelation of each whole chain, rank normalised, the smaller of the
# bulk and folded; the one definition summary(), fit$rhat and compute_mcmc_diagnostics() report
.lame_ess_split <- function(x) {
	x <- as.matrix(x)
	zb <- .lame_rank_z(x)
	zt <- .lame_rank_z(abs(x - stats::median(x)))
	tau <- function(cols) {
		t <- suppressWarnings(max(
			.lame_within_tau(zb[, cols, drop = FALSE]),
			.lame_within_tau(zt[, cols, drop = FALSE]),
			na.rm = TRUE
		))
		if (is.finite(t)) t else 1
	}
	half <- nrow(x) %/% 2L
	c(
		ess = min(half, half / tau(seq_len(ncol(x)))),
		ess_chain = min(half, half / vapply(seq_len(ncol(x)), tau, numeric(1)))
	)
}

# variance components the model of a fit does not have, on every route: ve of a binary or ordinal
# family (fixed at 1); cab, vb and rho of a symmetric model (one effect per actor, one cell per dyad);
# cab and rho of a two-mode model (the effects of two sets of actors, no pair of cells); rho of a fit
# without a dyadic correlation
.lame_vc_absent <- function(x) {
	unique(c(
		if (isTRUE(x$family %in% c("binary", "ordinal"))) "ve",
		if (isTRUE(x$symmetric)) c("cab", "vb", "rho"),
		if (identical(x$mode, "bipartite")) c("cab", "rho"),
		if (isFALSE(x$dcor)) "rho"
	))
}

# R-hat of a draws-by-chains matrix with the effective draws per split chain (pooled over the chains,
# and of the chain with the fewest), the split length and the split count; the effective draws come
# from the autocorrelation of each whole chain, rank normalised, the smaller of the bulk and folded
.lame_rhat_parts <- function(x) {
	out <- c(rhat = NA_real_, ess = NA_real_, ess_chain = NA_real_, n = NA_real_, chains = NA_real_)
	x <- as.matrix(x)
	out["rhat"] <- .lame_rhat_chains(x)
	if (!is.finite(out["rhat"])) return(out)
	e <- .lame_ess_split(x)
	half <- nrow(x) %/% 2L
	out["ess"] <- e[["ess"]]
	out["ess_chain"] <- e[["ess_chain"]]
	out["n"] <- half
	out["chains"] <- 2 * ncol(x)
	out
}

# integrated autocorrelation time of a draws-by-chains matrix from the autocovariances within
# chains (each about its own mean, averaged over chains), by Geyer's initial monotone sequence;
# at least 1
.lame_within_tau <- function(m) {
	n <- nrow(m)
	mc <- sweep(m, 2L, colMeans(m))
	acov <- function(t) {
		early <- mc[seq_len(n - t), , drop = FALSE]
		late <- mc[t + seq_len(n - t), , drop = FALSE]
		mean(colSums(early * late)) / n
	}
	v0 <- acov(0L)
	if (!is.finite(v0) || v0 <= 0) return(NA_real_)
	tau <- -1
	prev <- Inf
	for (k in seq(0L, n - 2L, by = 2L)) {
		p <- (acov(k) + acov(k + 1L)) / v0
		if (p <= 0) break
		p <- min(p, prev)
		tau <- tau + 2 * p
		prev <- p
	}
	max(tau, 1)
}

# split R-hat that settled chains exceed with probability a: for k split chains of n draws with e
# effective draws each, R-hat^2 = (n - 1) / n * (1 + F / (e - 1)) with F ~ F(k - 1, k (e - 1))
.lame_rhat_bound <- function(a, n, k, e) {
	e <- pmin(pmax(e, 2), n)
	sqrt((n - 1) / n * (1 + stats::qf(1 - a, k - 1, k * (e - 1)) / (e - 1)))
}

# probability that `threshold` flags chains delta posterior sds apart (two chains delta apart, any
# others between them): their squared split R-hat is about (n - 1) / n * (1 + F / (e - 1)), F
# noncentral F(k - 1, k (e - 1)) with noncentrality e * delta^2
.lame_rhat_power <- function(threshold, n, k, e, delta = .lame_chain_detect_sd) {
	e <- pmin(pmax(e, 2), n)
	f <- (e - 1) * (threshold^2 * n / (n - 1) - 1)
	stats::pf(f, k - 1, k * (e - 1), ncp = e * delta^2, lower.tail = FALSE)
}

# effective draws per split chain from which the threshold of a test at level a on k split chains
# of n draws flags chains .lame_chain_detect_sd posterior sds apart with probability
# .lame_chain_detect_power (the power rises with e)
.lame_rhat_ess_needed <- function(a, n, k) {
	gap <- function(e, n, k) {
		m <- max(n, e)
		thr <- max(.lame_chain_rhat_max, .lame_rhat_bound(a, m, k, e))
		.lame_rhat_power(thr, m, k, e) - .lame_chain_detect_power
	}
	key <- paste(n, k)
	u <- !duplicated(key)
	root <- mapply(function(n, k) stats::uniroot(gap, c(2, 1e5), n = n, k = k, tol = 1e-4)$root, n[u], k[u])
	unname(root[match(key, key[u])])
}

# the series the gate flags: R-hat above the threshold (1.05 for a table without one), chains
# constant at different values, and series with too few effective draws to compare the chains
.lame_gate_flagged <- function(tab, rhat_max = .lame_chain_rhat_max) {
	thr <- if (is.null(tab$threshold)) rep(rhat_max, nrow(tab)) else pmax(rhat_max, tab$threshold)
	thr[!is.finite(thr)] <- rhat_max
	few <- if (is.null(tab$informative)) logical(nrow(tab)) else tab$informative %in% FALSE
	tab[!is.na(tab$rhat) & (tab$rhat > thr | few), , drop = FALSE]
}

# flagged series (rows of .lame_gate_flagged) that are flagged only for too few effective draws
.lame_gate_short <- function(bad, rhat_max = .lame_chain_rhat_max) {
	thr <- if (is.null(bad$threshold)) rep(rhat_max, nrow(bad)) else pmax(rhat_max, bad$threshold)
	thr[!is.finite(thr)] <- rhat_max
	is.finite(bad$rhat) & bad$rhat <= thr
}

# why each flagged series (rows of .lame_gate_flagged) was flagged
.lame_gate_text <- function(bad, rhat_max = .lame_chain_rhat_max) {
	if (nrow(bad) == 0L) return(character(0))
	thr <- if (is.null(bad$threshold)) rep(rhat_max, nrow(bad)) else pmax(rhat_max, bad$threshold)
	thr[!is.finite(thr)] <- rhat_max
	out <- sprintf("%s (R-hat %.3f above %.3f)", bad$parameter, bad$rhat, thr)
	few <- .lame_gate_short(bad, rhat_max)
	if (any(few)) out[few] <- sprintf(
		"%s (%.0f effective draws per split chain, %.0f needed to compare the chains)",
		bad$parameter[few],
		floor(bad$ess[few]),
		ceiling(bad$ess_needed[few])
	)
	flat <- is.infinite(bad$rhat)
	out[flat] <- sprintf("%s (constant at different values in different chains)", bad$parameter[flat])
	out
}

# nscan at which every flagged series short of effective draws would hold a quarter more than it
# needs (at the same autocorrelation), rounded up to two significant digits and then to a multiple of
# odens; nscan when none is short
.lame_gate_nscan <- function(bad, nscan, odens = 1L) {
	few <- .lame_gate_short(bad) & bad$informative %in% FALSE & is.finite(bad$ess) & bad$ess > 0
	if (!any(few)) return(nscan)
	x <- nscan * max(1, .lame_chain_ess_margin * max(bad$ess_needed[few] / bad$ess[few]))
	step <- 10^max(0, floor(log10(x)) - 1)
	ceiling(ceiling(x / step) * step / odens) * odens
}

# the state a chain continues from: the exact checkpoint of a tempered chain, else its start values
.lame_chain_state <- function(fit) {
	if (!is.null(fit$tempered_checkpoint)) fit["tempered_checkpoint"] else .lame_continue_state(fit$start_vals)
}

# start values that continue a chain (lame_resume(), chain extensions): their checkpoint must match the
# model's layout, where a fit's start values handed to another model start from their state slots
.lame_continue_state <- function(sv) {
	if (is.list(sv)) attr(sv, "lame_continue") <- TRUE
	sv
}

# lean-first ladder: a several-chain binary dynamic_uv lame() call starts with a lean pilot block;
# the first block runs lean when the scaled pilot passes the gate, else on the full schedule
.lame_lean_class <- function(args, fn) {
	f <- formals(fn)
	arg <- function(nm) if (!is.null(args[[nm]])) args[[nm]] else eval(f[[nm]])[1L]
	if (!identical(arg("family"), "binary") || !isTRUE(arg("dynamic_uv")) || isTRUE(arg("symmetric"))) return(FALSE)
	if (!identical(arg("mode")[1L], "unipartite") || !(arg("dynamic_uv_kind")[1L] %in% c("ar1", "t"))) return(FALSE)
	R <- arg("R")
	Y <- args$Y
	y1 <- if (is.list(Y)) Y[[1L]] else Y
	nt <- if (is.list(Y)) length(Y) else if (length(dim(Y)) == 3L) dim(Y)[3L] else 1L
	is.numeric(R) && R[1L] >= 1 && nt >= 2L && length(dim(y1)) >= 2L && nrow(y1) == ncol(y1)
}
.lame_pilot_pass <- function(fits, scale) {
	gate <- .lame_gate_table(fits)
	ok <- is.finite(gate$ess) & is.finite(gate$ess_needed)
	any(ok) && all(gate$ess[ok] * scale >= gate$ess_needed[ok])
}

# run `chains` chains of `fun` ("ame" or "lame") on the evaluated `args`; returns the pooled
# fit, or the chain list when `as_list`; `start_list` holds per-chain start values
.lame_chains_run <- function(
	fun,
	args,
	chains,
	seeds,
	call,
	cores = NULL,
	caller = parent.frame(),
	as_list = FALSE,
	start_list = NULL,
	verbose = FALSE,
	plot = FALSE,
	resolved = NULL,
	input_prior = NULL
) {
	fn <- get(fun, envir = asNamespace("lame"), mode = "function")
	prior <- args$prior %||% list()
	K <- as.integer(.lame_chain_limit(prior))
	nscan <- args$nscan %||% eval(formals(fn)$nscan)
	burn <- args$burn %||% eval(formals(fn)$burn)
	odens <- args$odens %||% eval(formals(fn)$odens)
	cores <- .lame_chains_cores(cores, chains)
	seen <- new.env(); seen$keys <- character(0)
	if (is.null(start_list)) start_list <- vector("list", chains)
	if (!is.null(start_list[[1L]])) burn <- 0L
	if (is.null(input_prior)) input_prior <- prior
	# lean-first ladder: the pilot's length, and the schedule and burn-in of the next round
	nscan_p <- odens * max(.lame_chain_gate_min_draws, ceiling(nscan / (4 * odens)))
	pilot <- identical(fun, "lame") && K > 0L && chains > 1L && all(vapply(start_list, is.null, logical(1))) &&
		2 * nscan_p <= nscan && !identical(args$method, "als") &&
		isTRUE(tryCatch(.lame_lean_class(args, fn), error = .lame_halt_through(function(e) FALSE)))
	p0 <- as.integer(pilot)
	lean_next <- pilot
	burn_next <- 0L
	# chunked likelihood storage: one directory per chain, rewritten by each extension
	ll_base <- if (identical(fun, "lame") && identical(args$save_log_lik, "chunked") &&
			!identical(args$sampler, "tempered")) {
		sub("[/\\\\]+$", "", args$log_lik_path %||% tempfile(pattern = "lame_loglik_"))
	} else NULL
	# the seed of chain j in round r: the chain's seed moved by the sweeps run before the round, and for each
	# extension by the distance between the chains' seeds as well. The chains are 1000 apart, so a seed moved by
	# the sweeps alone meets another chain's after 1000 of them, and two blocks run on the same random numbers
	# are near copies (.lame_chains_pool() and lame_resume() follow the same rule)
	spread <- max(seeds) - min(seeds)
	round_seed <- function(j, r) seeds[j] + (if (r > 0L) burn + offset + max(0L, r - p0) * spread else 0)
	# the arguments of chain j in round r (0: the first run)
	chain_args <- function(j, r, prev) {
		a <- args
		a$chains <- 1L
		a$cores <- NULL
		a$seed <- round_seed(j, r)
		a$nscan <- nscan_r
		a$verbose <- FALSE
		a$plot <- FALSE
		for (nm in c("out_file", "checkpoint_path")) if (!is.null(a[[nm]])) a[[nm]] <- .lame_chain_path(a[[nm]], j)
		if (!is.null(ll_base)) a$log_lik_path <- paste0(ll_base, "_chain", j)
		cont <- r > 0L || !is.null(start_list[[j]])
		use_resolved <- cont && identical(fun, "lame") && !is.null(resolved)
		pr <- if (use_resolved) resolved else prior
		attr(pr, "lame_chain_block") <- list(mc = call, k = r, record = TRUE, nopolicy = TRUE, lean = lean_next)
		if (use_resolved) attr(pr, "lame_checkpoint_input_prior") <- input_prior
		a$prior <- pr
		if (r > 0L) { a$start_vals <- prev[[j]]; a$burn <- burn_next }
		else if (!is.null(start_list[[j]])) { a$start_vals <- start_list[[j]]; a$burn <- 0L }
		a
	}
	run_round <- function(r, prev) {
		# the chains of the first round take their shared start-up values from the parent, computed once
		# (forked chains, and chains run one after another alike)
		a1 <- if (r == 0L && fun %in% c("lame", "ame") && chains > 1L) chain_args(1L, r, prev)
		if (!is.null(a1) && is.null(a1$start_vals) &&
				(identical(a1$family, "poisson") || isTRUE(a1$dynamic_uv)) && !identical(a1$method, "als")) {
			on.exit(.ame_core_env$startup <- NULL, add = TRUE)
			.lame_startup_record(fn, a1)
		}
		# chains run one after another share what is left of the time budget: each samples for an equal
		# part of it, counted from its own start (a chain's fit is assembled after its sampling stops, which
		# would otherwise use up the time of the chains that follow)
		budget <- args$max_seconds %||% Inf
		clock <- function() .lame_monotonic_seconds() - (.ame_core_env$call_start %||% .lame_monotonic_seconds())
		share <- if (is.numeric(budget) && length(budget) == 1L && is.finite(budget) && chains > 1L && cores <= 1L) {
			max(budget - clock(), 0) / chains
		}
		# after a chain that ends in an interrupt or a time limit (.lame_halts) no further chain starts here;
		# its condition is raised below, once the warnings and messages of the chains run are given
		halted <- FALSE
		rs <- .lame_chains_map(chains, function(j) {
			if (halted) return(list(res = NULL, conds = list()))
			a <- chain_args(j, r, prev)
			if (!is.null(share)) a$max_seconds <- clock() + share
			out <- .lame_chain_worker(fn, a)
			halted <<- .lame_halts(out$res)
			out
		}, cores)
		.lame_chains_resignal(rs, seen)
		res <- lapply(rs, `[[`, "res")
		# each chain's record keeps the budget of the call, not its share
		if (!is.null(share)) for (j in seq_along(res)) {
			if (is.list(res[[j]]) && !is.null(res[[j]][["max_seconds"]])) res[[j]][["max_seconds"]] <- budget
		}
		errs <- Filter(function(x) inherits(x, "error"), res)
		if (length(errs) > 0L) stop(errs[[1L]])
		res
	}
	# the chains run without a progress bar (several would write over each other): a verbose run is told so
	# at its start, and each chain reports when a block of sweeps is done
	if (isTRUE(verbose)) cli::cli_inform(c(
		"i" = "Running {chains} chains {if (cores > 1L) 'side by side' else 'one after another'}; each reports when a block of its sweeps is done."
	))
	say <- function(r) {
		if (!isTRUE(verbose)) return(invisible())
		what <- if (r < p0) "pilot" else if (r == p0) "run" else paste0("extension ", r - p0)
		for (j in seq_len(chains)) {
			# a block the time limit cut short is not complete
			done <- if (is.list(res[[j]]) && isTRUE(res[[j]]$terminated_early)) "stopped at the time limit" else "complete"
			cli::cli_inform(c("i" = "Chain {j} of {chains} (seed {round_seed(j, r)}): {what} {done}."))
		}
	}
	triggers <- list()
	r <- 0L
	# sweeps of the discarded blocks, and the length of the current one
	offset <- 0
	nscan_r <- if (pilot) nscan_p else nscan
	prev <- NULL
	unsettled <- NULL
	# returned unsettled without the lame_chain_unsettled warning (chains too short, or max_seconds);
	# the record keeps the arguments so lame_resume() continues every chain
	quiet <- FALSE
	# under a time budget the last complete round is kept: it is returned if the time runs out during the next
	timed <- is.finite(args$max_seconds %||% Inf)
	last <- NULL
	keep_last <- function() if (timed) list(fits = fits, nscan_r = nscan_r, offset = offset, gate = gate, r = r,
		triggers = triggers, lean = lean)
	res <- run_round(0L, NULL)
	# the record of the start of the run (from ALS or not) is that of its first round
	als0 <- if (is.list(res[[1L]])) res[[1L]][["als_start"]]
	say(0L)
	repeat {
		fits <- res
		# a block on the lean schedule says nothing of the full schedule's draws, so the next one keeps
		# its length
		lean <- FALSE
		for (j in seq_along(fits)) if (is.list(fits[[j]]) && isTRUE(fits[[j]]$lean_block)) {
			lean <- TRUE
			fits[[j]]$lean_block <- NULL
		}
		if (identical(fun, "lame") && is.null(resolved)) {
			resolved <- fits[[1L]]$prior
			if (!is.null(fits[[1L]]$refit_options$prior)) input_prior <- fits[[1L]]$refit_options$prior
		}
		if (identical(fun, "lame") && is.null(resolved)) stop("internal: no resolved prior")
		early <- any(vapply(fits, function(f) isTRUE(f$terminated_early), logical(1)))
		moving <- lapply(fits, function(f) if (early) NULL else .lame_chain_moving(f, n_chains = length(fits)))
		gate <- if (early) .lame_gate_table(list()) else .lame_gate_table(fits)
		if (early) {
			# the round cut short is dropped for the last complete one (a lean pilot only when the cut round
			# stored no draw)
			if (!is.null(last) && (!last$lean || all(vapply(fits, .lame_has_no_draws, logical(1))))) {
				fits <- last$fits; nscan_r <- last$nscan_r; offset <- last$offset; gate <- last$gate; r <- last$r
				triggers <- last$triggers
			}
			unsettled <- .lame_chain_stopped_text
			quiet <- TRUE
			break
		}
		if (r < p0) {
			last <- keep_last()
			lean_next <- lean && .lame_pilot_pass(fits, nscan / nscan_p)
			burn_next <- if (lean_next) 0L else as.integer(burn)
			offset <- offset + nscan_r
			nscan_r <- nscan
			prev <- lapply(fits, .lame_chain_state)
			rm(fits, res)
			r <- r + 1L
			res <- run_round(r, prev)
			say(r)
			next
		}
		bad <- .lame_gate_flagged(gate)
		drift_txt <- unlist(
			lapply(
				seq_along(moving),
				function(j) if (!is.null(moving[[j]]) && nrow(moving[[j]]) > 0L) paste0(
					"chain ",
					j,
					": ",
					moving[[j]]$text
				)
			)
		)
		rhat_txt <- .lame_gate_text(bad)
		short <- .lame_gate_short(bad)
		if (length(drift_txt) == 0L && length(rhat_txt) == 0L) break
		if (isTRUE(verbose)) cli::cli_inform(
			c("i" = "The chains are not settled ({paste(c(drift_txt, rhat_txt), collapse = ', ')}); round {r - p0} of {K}.")
		)
		# chains that do not disagree but are still too short to compare are returned, not refused
		if (r - p0 >= K && length(drift_txt) == 0L && all(short)) {
			cli::cli_warn(
				c(
					"The chains hold too few effective draws to be compared on {rhat_txt}, after {r - p0} extension{?s}.",
					"i" = "Continue them with {.code lame_resume(fit, nscan = {(.lame_gate_nscan(bad, nscan_r, odens))})}."
				),
				class = "lame_chain_not_compared"
			)
			unsettled <- rhat_txt
			quiet <- TRUE
			break
		}
		if (r - p0 >= K) {
			unsettled <- c(drift_txt, rhat_txt)
			break
		}
		last <- keep_last()
		triggers[[length(triggers) + 1L]] <- c(drift_txt, rhat_txt)
		offset <- offset + nscan_r
		# series short of effective draws get a block long enough to hold them
		if (any(short) && !lean) nscan_r <- min(max(nscan_r, .lame_gate_nscan(bad[short, , drop = FALSE], nscan_r, odens)), .lame_chain_nscan_max * nscan)
		# a full block after a lean one repeats the call's burn-in
		burn_next <- if (lean) as.integer(burn) else 0L
		lean_next <- FALSE
		prev <- lapply(fits, .lame_chain_state)
		rm(fits, res)
		r <- r + 1L
		res <- run_round(r, prev)
		say(r)
	}
	# the chains that stored no draw, said once for the fit that is returned
	.lame_chains_no_draws(fits, seen)
	.lame_chains_custom_gof(seen)
	pooled <- .lame_chains_pool(
		fits,
		seeds,
		burn,
		nscan_r,
		max(0L, r - p0),
		triggers,
		call,
		args,
		gate,
		as_list = as_list,
		unsettled = unsettled,
		discarded = offset
	)
	# the refit record and the record of the start describe the call, not the last block (its length, its
	# burn-in and its seed), as on one chain: lfo_lame(refit = TRUE) and the other refits read them
	call_record <- function(f, j) {
		want <- list(seed = seeds[j], burn = burn, nscan = nscan)
		if (is.list(f[["refit_options"]])) for (k in names(want)) {
			if (!isTRUE(f$refit_options[[k]] == want[[k]])) f$refit_options[[k]] <- want[[k]]
		}
		if (!is.null(als0) && !identical(f[["als_start"]], als0)) f$als_start <- als0
		if (is.data.frame(f[["record"]][["chains"]])) f$record$chains$nscan <- as.numeric(nscan)
		f
	}
	pooled <- if (as_list) Map(call_record, pooled, seq_along(pooled)) else call_record(pooled, 1L)
	if (!is.null(unsettled) && !quiet) {
		cli::cli_warn(
			.lame_chain_unsettled_text(unsettled, r - p0, nscan_r, K, "moving", what = "chains"),
			class = "lame_chain_unsettled",
			moving = unsettled,
			extensions = as.integer(r - p0),
			call = caller
		)
	}
	pooled
}

# the pooled fit (or the list of chain fits) with the chain records
.lame_chains_pool <- function(
	fits,
	seeds,
	burn,
	nscan,
	extensions,
	triggers,
	call,
	args,
	gate,
	as_list = FALSE,
	unsettled = NULL,
	discarded = extensions * nscan
) {
	chains <- length(fits)
	K <- as.integer(.lame_chain_limit(args$prior %||% list()))
	# where a continuation of each chain starts, short of the distance between the chains' seeds that
	# lame_resume() adds for a fit of several chains (the rule of round_seed() in .lame_chains_run())
	next_seeds <- seeds + burn + discarded + nscan + extensions * (max(seeds) - min(seeds))
	rec <- .lame_chain_record(K, extensions, nscan, triggers, NA_real_, settled = is.null(unsettled))
	rec$discarded_sweeps <- as.integer(discarded)
	rec$block_nscan <- as.integer(nscan)
	rec$next_seed <- NULL
	rec$rhat_max <- .lame_chain_rhat_max
	rec$detect_sd <- .lame_chain_detect_sd
	rec$detect_power <- .lame_chain_detect_power
	rec$rhat <- gate
	rec$chains <- chains
	rec$next_seeds <- next_seeds
	if (!is.null(unsettled)) { rec$moving <- unsettled; rec$call_args <- args }
	for (j in seq_len(chains)) fits[[j]]$chain_id <- j
	# the record of the run (R/fit_record.R): every chain with the seed and burn-in of the call, the draws
	# of its last block, the seed its continuation starts from and whether the time limit stopped it
	chain_rows <- .lame_record_pool(lapply(fits, .lame_record))$chains
	chain_rows$seed <- seeds
	chain_rows$burn <- burn
	chain_rows$next_seed <- next_seeds
	# a run the time limit stopped says so, also when the round returned is the last complete one
	if (identical(unsettled, .lame_chain_stopped_text)) for (j in seq_len(chains)) fits[[j]]$terminated_early <- TRUE
	chain_rows$stopped <- vapply(fits, function(f) isTRUE(f$terminated_early), logical(1))
	for (j in seq_len(chains)) if (is.list(fits[[j]][["record"]])) fits[[j]]$record$chains <- chain_rows[j, , drop = FALSE]
	if (as_list) {
		for (j in seq_len(chains)) {
			fits[[j]]$auto_extend <- rec
			rownames(fits[[j]]$record$chains) <- NULL
		}
		return(fits)
	}
	start_list <- lapply(fits, .lame_chain_state)
	empty <- all(vapply(fits, .lame_has_no_draws, logical(1)))
	# a run that stored no draws has nothing to diagnose
	diag <- if (empty) NULL else tryCatch(
		suppressMessages(suppressWarnings(.lame_chains_diagnose(fits))),
		error = .lame_halt_through(function(e) {
			cli::cli_warn(
				c(
					"The pooled convergence diagnostics could not be computed, so {.code fit$diagnostics} is empty.",
					"x" = "{conditionMessage(e)}"
				),
				class = "lame_diagnostics_unavailable"
			)
			NULL
		})
	)
	fits_slim <- fits
	for (j in seq_len(chains)) fits_slim[[j]]$chain_summary <- NULL
	# no chain stored a draw: the fit of the first chain, with the chain records
	pooled <- if (empty) fits_slim[[1L]] else suppressWarnings(suppressMessages(.lame_combine_chains(fits_slim, diagnostics = FALSE)))
	# which chains the fit holds, written from its record (the count, the seeds, the chain of each draw)
	pooled$record$chains <- chain_rows
	pooled <- .lame_record_views(pooled)
	if (identical(pooled[["sampler"]], "tempered")) pooled <- .lame_tempered_pool(pooled, fits)
	pooled$chain_summary <- NULL
	pooled$chain_id <- NULL
	pooled$diagnostics <- diag
	pooled$call <- call
	pooled$data_print <- fits[[1L]][["data_print", exact = TRUE]] %||% pooled[["data_print", exact = TRUE]]
	pooled$rhat <- gate
	pooled$chain_start_vals <- start_list
	pooled$auto_extend <- rec
	if (empty) pooled <- .lame_empty_draws(pooled)
	pooled
}

# the fingerprint of the data as the user gave them (fit$data_print), read by every chain of the
# call in place of its own: a chain is given the data after the default names are put on
.lame_with_input_print <- function(print, expr) {
	was <- .ame_core_env$input_print
	.ame_core_env$input_print <- print
	on.exit(.ame_core_env$input_print <- was, add = TRUE)
	expr
}

# the chains of a user's ame() call; `env` is the frame of ame() after its early
# argument handling
# the pooled fit of several chains keeps the arguments of the user's call, once
.lame_keep_values <- function(fit, env) {
	if (inherits(fit, "ame")) fit$call_values <- get0(".lame_call_values", envir = env, inherits = FALSE)
	fit
}

.lame_chains_from_ame <- function(env, mc, chains) {
	fm <- setdiff(names(formals(ame)), c("...", "chains", "cores"))
	args <- mget(intersect(fm, ls(env, all.names = TRUE)), envir = env)
	cores <- get("cores", envir = env, inherits = FALSE)
	caller <- parent.frame(2L)
	.lame_keep_values(.lame_with_input_print(
		get0(".lame_input_print", envir = env, inherits = FALSE),
		.lame_chains_entry("ame", args, chains, mc, cores, caller)
	), env)
}

# the chains of a user's lame() call: `ctx` holds the evaluated arguments the user
# supplied (after any conversion of the input)
.lame_chains_from_lame <- function(env, ctx, chains) {
	args <- ctx$args
	for (nm in c("seed", "burn", "nscan", "odens", "prior", "verbose", "plot")) {
		args[nm] <- list(get(nm, envir = env, inherits = FALSE))
	}
	args$chains <- NULL
	cores <- get("cores", envir = env, inherits = FALSE)
	args$cores <- NULL
	# max_seconds counts from this call: its chains (and their start-up record) inherit its start time
	was <- .ame_core_env$call_start
	.ame_core_env$call_start <- get(".lame_start_time", envir = env, inherits = FALSE)
	on.exit(.ame_core_env$call_start <- was, add = TRUE)
	.lame_keep_values(.lame_with_input_print(
		get0(".lame_input_print", envir = env, inherits = FALSE),
		.lame_chains_entry("lame", args, chains, ctx$mc, cores, ctx$caller)
	), env)
}

.lame_chains_entry <- function(fun, args, chains, call, cores, caller) {
	prior <- args$prior %||% list()
	as_list <- isTRUE(attr(prior, "lame_chain_list", exact = TRUE))
	if (as_list) { attr(prior, "lame_chain_list") <- NULL; args$prior <- prior }
	if (!is.numeric(args$seed) || length(args$seed) != 1L || !is.finite(args$seed)) args$seed <- 6886
	seeds <- as.numeric(args$seed) + 1000 * (seq_len(chains) - 1L)
	verbose <- isTRUE(args$verbose)
	plot <- isTRUE(args$plot)
	out <- .lame_chains_run(
		fun,
		args,
		chains,
		seeds,
		call,
		cores = cores,
		caller = caller,
		as_list = as_list,
		verbose = verbose,
		plot = plot
	)
	if (plot && !as_list) tryCatch(plot(out), error = .lame_halt_through(function(e) NULL))
	out
}

# start-up values that every chain computes alike whatever its seed: the parent records them
# once before forking, and each chain replays the value whose inputs match its own
.lame_startup_value <- function(tag, key, compute) {
	st <- .ame_core_env$startup
	if (is.null(st)) return(compute())
	if (identical(st$mode, "replay")) {
		hit <- st$items[[tag]]
		if (!is.null(hit) && identical(hit$key, key)) {
			if (!is.null(hit$rng)) assign(".Random.seed", hit$rng, envir = globalenv())
			return(hit$value)
		}
		return(compute())
	}
	rng0 <- get0(".Random.seed", envir = globalenv(), inherits = FALSE)
	value <- compute()
	rng1 <- get0(".Random.seed", envir = globalenv(), inherits = FALSE)
	# a computation that sets its own seed: the chains take its end state of the generator
	.ame_core_env$startup$items[[tag]] <- list(key = key, value = value, rng = if (!identical(rng0, rng1)) rng1)
	value
}

# the end of the start-up in a recording run
.lame_startup_done <- function() {
	if (identical(.ame_core_env$startup$mode, "record")) {
		stop(structure(class = c("lame_startup_recorded", "condition"), list(message = "start-up recorded", call = NULL)))
	}
	invisible(NULL)
}

# record the start-up values of chain call `a` of `fn` in the parent, before the chains are forked
.lame_startup_record <- function(fn, a) {
	.ame_core_env$startup <- list(mode = "record", items = list())
	tryCatch(
		suppressWarnings(suppressMessages(do.call(fn, a))),
		lame_startup_recorded = function(e) NULL,
		error = .lame_halt_through(function(e) NULL)
	)
	.ame_core_env$startup$mode <- "replay"
	invisible(NULL)
}
