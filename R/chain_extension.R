# chain policy of ame() and lame(): continue a chain that is still moving at the end of the
# post-burn run, and return it with a classed warning (fit$auto_extend$settled = FALSE) if it still
# moves after the extensions

# thresholds of the check (see .lame_chain_moving): the smallest standardised difference flagged
# (raised to the Sidak bound of the series tested, see .lame_chain_z_bound) and the smallest shift
.lame_chain_z_max <- 3
.lame_chain_sd_min <- 0.5
.lame_chain_n_batch <- 10L
.lame_chain_default_extensions <- 3L

# scalar series the check monitors: intercept, va, vb, ve, rho, free ordinal cutpoints and the
# dynamic hyperparameters, leaving out quantities the fit reports as not estimated
.lame_chain_series <- function(fit) {
	reason <- .lame_ab_var_unident_reason(fit)
	hidden <- character(0)
	if (!is.na(reason)) hidden <- .lame_ab_var_hidden_rows(reason)
	coef_reason <- .lame_ab_coef_reason(fit)
	series <- list()
	B <- fit$BETA
	if (!is.null(B) && length(B) > 0L) {
		if (length(dim(B)) == 3L) B <- apply(B, c(1L, 2L), mean)
		if (NCOL(B) > 0L) {
			nm <- colnames(B) %||% paste0("beta", seq_len(NCOL(B)))
			keep <- setdiff(nm, .lame_ab_coef_hidden_rows(coef_reason, nm))
			if (length(keep) > 0L) {
				k <- which(nm == (if ("intercept" %in% keep) "intercept" else keep[1L]))[1L]
				series[[nm[k]]] <- B[, k]
			}
		}
	}
	if (!is.null(fit$VC) && !is.null(colnames(fit$VC))) {
		for (v in setdiff(intersect(colnames(fit$VC), c("va", "vb", "ve", "rho")), hidden)) series[[v]] <- fit$VC[, v]
	}
	# the free cutpoints of an explicit ordinal fit
	A <- fit$ALPHA
	if (is.matrix(A) && ncol(A) > 0L) {
		nm_a <- colnames(A) %||% paste0("alpha_", seq_len(ncol(A)) + 1L)
		for (j in seq_len(ncol(A))) series[[nm_a[j]]] <- A[, j]
	}
	for (v in setdiff(c("rho_ab", "sigma_ab", "rho_uv", "sigma_uv", "pi_snap"), hidden)) {
		if (is.numeric(fit[[v]]) && length(fit[[v]]) > 1L) series[[v]] <- as.numeric(fit[[v]])
	}
	# long-run means of the ar1 coefficient paths
	M <- fit$MU_BETA
	if (is.matrix(M) && nrow(M) > 1L) for (j in seq_len(ncol(M))) series[[paste0("mu_beta[", colnames(M)[j], "]")]] <- M[, j]
	series
}

# first third against last third of each series with batch-means standard errors (n_batch batches
# per third): both means, the standardised difference z, its Welch degrees of freedom and the shift
# in posterior sds
.lame_chain_stats <- function(series, n_batch = .lame_chain_n_batch) {
	empty <- data.frame(
		parameter = character(0),
		mean_first = numeric(0),
		mean_last = numeric(0),
		z = numeric(0),
		df = numeric(0),
		shift = numeric(0),
		stringsAsFactors = FALSE
	)
	if (length(series) == 0L) return(empty)
	n <- min(lengths(series))
	if (n < 6L * n_batch) return(empty)
	batch_var <- function(s) {
		id <- rep(seq_len(n_batch), each = ceiling(length(s) / n_batch))[seq_along(s)]
		bm <- tapply(s, id, mean)
		c(v = stats::var(bm) / length(bm), df = length(bm) - 1)
	}
	third <- n %/% 3L
	rows <- lapply(names(series), function(v) {
		s <- series[[v]][seq_len(n)]
		# skip a constant series; the floor is relative so a normal fit's check does not depend on the
		# response unit
		if (!all(is.finite(s)) || stats::sd(s) <= 1e-10 * max(abs(s))) return(NULL)
		a <- s[seq_len(third)]
		b <- s[(n - third + 1L):n]
		va <- batch_var(a)
		vb <- batch_var(b)
		z <- (mean(b) - mean(a)) / sqrt(va[["v"]] + vb[["v"]])
		df <- (va[["v"]] + vb[["v"]])^2 / (va[["v"]]^2 / va[["df"]] + vb[["v"]]^2 / vb[["df"]])
		data.frame(
			parameter = v,
			mean_first = mean(a),
			mean_last = mean(b),
			z = z,
			df = df,
			shift = (mean(b) - mean(a)) / stats::sd(s),
			stringsAsFactors = FALSE
		)
	})
	rows <- rows[!vapply(rows, is.null, logical(1))]
	if (length(rows) == 0L) return(empty)
	do.call(rbind, rows)
}

# series whose first and last thirds differ by more than z_max standard errors and sd_min posterior
# sds; zero rows when the chain has settled, with a `text` column "name (a to b)". Without z_max the
# threshold is the bound for the series of `n_chains` chains (see .lame_chain_z_bound)
.lame_chain_moving <- function(
	fit,
	z_max = NULL,
	sd_min = .lame_chain_sd_min,
	n_batch = .lame_chain_n_batch,
	n_chains = 1L
) {
	st <- .lame_chain_stats(.lame_chain_series(fit), n_batch)
	if (is.null(z_max)) z_max <- .lame_chain_z_bound(n_chains * nrow(st), st$df)
	flag <- is.finite(st$z) & abs(st$z) > z_max & abs(st$shift) > sd_min
	st <- st[flag, , drop = FALSE]
	st$text <- sprintf("%s (%.3g to %.3g)", st$parameter, st$mean_first, st$mean_last)
	st
}

# z threshold for m tested series: the two-sided Sidak quantile of t on `df` degrees of freedom
# (the batch-means standard error is itself estimated) at the family-wise level `alpha`, never
# below .lame_chain_z_max
.lame_chain_z_bound <- function(m, df = Inf, alpha = .lame_chain_alpha) {
	a <- 1 - (1 - alpha)^(1 / max(1, m))
	df[!is.finite(df) | df < 1] <- Inf
	pmax(.lame_chain_z_max, stats::qt(1 - a / 2, df))
}

# prior$chain_extensions: continuations of a flagged chain before it is returned unsettled (0 returns it at the first flag)
.lame_chain_limit <- function(prior) {
	k <- if (is.list(prior)) prior[["chain_extensions"]] else NULL
	if (is.null(k)) return(.lame_chain_default_extensions)
	k
}

.lame_chain_check_prior <- function(prior) {
	k <- if (is.list(prior)) prior[["chain_extensions"]] else NULL
	if (!is.null(k) && (!is.numeric(k) || length(k) != 1L || !is.finite(k) || k < 0 || k != floor(k))) {
		cli::cli_abort("prior$chain_extensions must be a non-negative whole number.")
	}
	invisible(TRUE)
}

# record carried as fit$auto_extend by every checked fit
.lame_chain_record <- function(
	K,
	extensions = 0L,
	nscan = 0L,
	triggers = list(),
	next_seed = NA_real_,
	skipped = NULL,
	settled = TRUE
) {
	rec <- list(
		settled = settled,
		max_extensions = as.integer(K),
		extensions = as.integer(extensions),
		discarded_sweeps = as.integer(extensions) * as.integer(nscan),
		triggers = triggers,
		z_max = .lame_chain_z_max,
		alpha = .lame_chain_alpha,
		sd_min = .lame_chain_sd_min,
		next_seed = next_seed
	)
	if (!is.null(skipped)) rec$skipped <- skipped
	rec
}

# chain policy for lame()

# a do.call(lame, args) call holds the function itself as its head; it becomes `pkg::fun`,
# so the fit does not carry the function
.lame_call_head <- function(mc, fun) {
	if (is.function(mc[[1L]])) mc[[1L]] <- call("::", as.name("lame"), as.name(fun))
	mc
}

# captured at the top of lame(): either a continuation block of an extension, or the user's call
# with the evaluated arguments a continuation reruns
.lame_chain_enter <- function(env, mc, caller) {
	prior <- get("prior", envir = env, inherits = FALSE)
	blk <- attr(prior, "lame_chain_block", exact = TRUE)
	if (!is.null(blk)) return(
		list(block = TRUE, mc = blk$mc, record = isTRUE(blk$record), nopolicy = isTRUE(blk$nopolicy), lean = isTRUE(blk$lean))
	)
	supplied <- setdiff(names(mc)[-1L], "resume_from")
	nin <- get0("netify_input", envir = env, inherits = FALSE)
	if (is.list(nin) && isTRUE(nin$converted)) {
		supplied <- union(supplied, c("Y", "Xdyad", "Xrow", "Xcol", "mode", "family", "symmetric"))
	}
	supplied <- union(supplied, "verbose")
	ok <- TRUE
	args <- list()
	for (nm in supplied) {
		v <- tryCatch(list(get(nm, envir = env, inherits = FALSE)), error = function(e) NULL)
		if (is.null(v)) { ok <- FALSE; next }
		args[nm] <- v
	}
	K <- tryCatch(.lame_chain_limit(prior), error = function(e) .lame_chain_default_extensions)
	list(block = FALSE, mc = mc, args = args, ok = ok, K = K, caller = caller, record = FALSE)
}

# policy at the end of lame(): done = TRUE means `fit` is the value of the extended call; otherwise
# the caller attaches `record` to its own fit
.lame_chain_policy <- function(fit, ctx, env) {
	if (isTRUE(ctx$block)) return(list(done = FALSE, record = NULL))
	K <- as.integer(ctx$K)
	nscan <- get("nscan", envir = env, inherits = FALSE)
	burn <- get("burn", envir = env, inherits = FALSE)
	seed <- get("seed", envir = env, inherits = FALSE)
	next_seed <- as.numeric(seed) + burn + nscan
	if (isTRUE(fit$terminated_early)) {
		return(list(done = FALSE, record = .lame_chain_record(K, next_seed = next_seed, skipped = "max_seconds")))
	}
	moving <- .lame_chain_moving(fit)
	if (nrow(moving) == 0L) return(list(done = FALSE, record = .lame_chain_record(K, next_seed = next_seed)))
	input_prior <- get(".lame_input_prior", envir = env, inherits = FALSE)
	verbose <- isTRUE(get("verbose", envir = env, inherits = FALSE))
	max_seconds <- get("max_seconds", envir = env, inherits = FALSE)
	elapsed <- .lame_monotonic_seconds() - get(".lame_start_time", envir = env, inherits = FALSE)
	call_args <- ctx$args
	call_args$verbose <- verbose
	meta <- fit[intersect(c("call", "refit_options", "refit_data", "als_start"), names(fit))]
	resolved_prior <- fit$prior
	patch <- function(f) {
		for (nm in names(meta)) f[[nm]] <- meta[[nm]]
		f
	}
	spec <- list(
		K = K,
		nscan = nscan,
		seed = as.numeric(seed),
		burn = burn,
		verbose = verbose,
		call_env = env,
		resume_args = call_args,
		sampler = "lame",
		max_seconds = max_seconds,
		elapsed = elapsed,
		t0 = .lame_monotonic_seconds()
	)
	if (K == 0L || !isTRUE(ctx$ok)) {
		return(list(done = TRUE, fit = .lame_chain_unsettled(patch(fit), spec, list(moving$text), moving$text, 0L)))
	}
	prev <- fit["start_vals"]
	first_moving <- moving$text
	# free the sampler's frame; the flagged block's draws are discarded and only its final state continues
	rm(list = setdiff(ls(env, all.names = TRUE), c(".had_seed", ".old_seed")), envir = env)
	rm(fit, moving)
	run_block <- function(prev, k, seed_k, max_seconds_k) {
		a <- call_args
		pr <- resolved_prior
		attr(pr, "lame_checkpoint_input_prior") <- input_prior
		attr(pr, "lame_chain_block") <- list(mc = ctx$mc, k = k)
		a$prior <- pr
		a$start_vals <- prev$start_vals
		a$burn <- 0L
		a$nscan <- nscan
		a$seed <- seed_k
		if (is.finite(max_seconds_k)) a$max_seconds <- max_seconds_k
		do.call(lame, a, envir = ctx$caller)
	}
	list(done = TRUE, fit = .lame_chain_extend(prev, list(first_moving), spec, run_block, patch))
}

# continue the chain from `prev` until a block settles or K extensions are made; `run_block` runs
# nscan sweeps from the previous state and `patch` restores the user's call metadata on its fit
.lame_chain_extend <- function(prev, triggers, spec, run_block, patch) {
	K <- spec$K
	for (k in seq_len(K)) {
		if (isTRUE(spec$verbose)) {
			now <- paste(utils::tail(triggers, 1L)[[1L]], collapse = ", ")
			cli::cli_inform(c("i" = "The chain is still moving ({now}): extending ({k} of {K})."))
		}
		remaining <- Inf
		if (is.finite(spec$max_seconds)) {
			remaining <- max(
				1e-9,
				spec$max_seconds - (spec$elapsed + .lame_monotonic_seconds() - spec$t0)
			)
		}
		seed_k <- spec$seed + spec$burn + k * spec$nscan
		fit_k <- patch(run_block(prev, k, seed_k, remaining))
		if (isTRUE(fit_k$terminated_early)) {
			return(.lame_chain_unsettled(fit_k, spec, triggers, character(0), k, reason = "max_seconds"))
		}
		mv <- .lame_chain_moving(fit_k)
		if (nrow(mv) == 0L) {
			fit_k$auto_extend <- .lame_chain_record(
				spec$K,
				k,
				spec$nscan,
				triggers,
				spec$seed + spec$burn + (k + 1L) * spec$nscan
			)
			return(fit_k)
		}
		if (k == K) return(.lame_chain_unsettled(fit_k, spec, triggers, mv$text, k))
		triggers[[length(triggers) + 1L]] <- mv$text
		prev <- fit_k[intersect(c("start_vals", "tempered_checkpoint"), names(fit_k))]
		rm(fit_k, mv)
	}
}

# the fit of the last block, returned with a classed warning and auto_extend$settled = FALSE
.lame_chain_unsettled <- function(fit, spec, triggers, moving, extensions, reason = "moving") {
	nscan <- spec$nscan
	rec <- .lame_chain_record(
		spec$K,
		extensions,
		nscan,
		triggers,
		spec$seed + spec$burn + (extensions + 1L) * nscan,
		settled = FALSE
	)
	rec$moving <- moving
	rec$call_args <- if (is.function(spec$resume_args)) spec$resume_args() else spec$resume_args
	rec$sampler <- spec$sampler
	fit$auto_extend <- rec
	cli::cli_warn(
		.lame_chain_unsettled_text(moving, extensions, nscan, spec$K, reason),
		class = "lame_chain_unsettled",
		moving = moving,
		extensions = as.integer(extensions),
		call = spec$call_env
	)
	fit
}

# message of the unsettled-chain warning (values are written in; only cli markup is left)
.lame_chain_unsettled_text <- function(moving, extensions, nscan, K, reason, what = "chain") {
	made <- if (identical(reason, "max_seconds")) {
		paste0("The ", what, " had not settled: the time under {.arg max_seconds} ran out during extension ", extensions)
	} else if (extensions == 0L && K == 0L) {
		paste0("The ", what, " had not settled when it stopped and {.code prior$chain_extensions} is 0, so it was not extended")
	} else if (extensions == 0L) {
		paste0("The ", what, " had not settled when it stopped")
	} else {
		paste0(
			"The ", what, " had not settled after ", extensions, " extension", if (extensions == 1L) "" else "s",
			" (", format(extensions * nscan, big.mark = ","), " sweeps discarded)"
		)
	}
	still <- if (length(moving)) gsub("}", "}}", gsub("{", "{{", paste(moving, collapse = ", "), fixed = TRUE), fixed = TRUE) else ""
	c(
		paste0(made, if (nzchar(still)) paste0("; still moving: ", still, ".") else "."),
		"i" = paste0(
			"The draws of the last block of ", format(nscan, big.mark = ","), " sweeps are returned and ",
			"{.code fit$auto_extend$settled} is {.code FALSE}. Inspect the traces, continue with ",
			"{.code lame_resume(fit, nscan = ", nscan, ")}, or refit with a larger {.arg nscan} and {.arg burn}."
		)
	)
}

# chain policy for ame()

# policy at the end of ame(): `fun` is the sampler that produced `fit`, `env` the frame of ame()
.ame_chain_policy <- function(fit, env, fun) {
	prior <- get("prior", envir = env, inherits = FALSE)
	K <- as.integer(.lame_chain_limit(prior))
	nscan <- get("nscan", envir = env, inherits = FALSE)
	burn <- get("burn", envir = env, inherits = FALSE)
	seed <- get("seed", envir = env, inherits = FALSE)
	next_seed <- as.numeric(seed) + burn + nscan
	moving <- .lame_chain_moving(fit)
	if (nrow(moving) == 0L) {
		fit$auto_extend <- .lame_chain_record(K, next_seed = next_seed)
		return(fit)
	}
	nm <- intersect(names(formals(fun)), ls(env, all.names = TRUE))
	call_args <- mget(nm, envir = env)
	mc <- get("mc", envir = env, inherits = FALSE)
	resume_args <- function() {
		nm <- setdiff(intersect(names(formals(ame)), ls(env, all.names = TRUE)), "...")
		mget(nm, envir = env)
	}
	spec <- list(
		K = K,
		nscan = nscan,
		seed = as.numeric(seed),
		burn = burn,
		verbose = isTRUE(call_args$verbose),
		call_env = env,
		max_seconds = Inf,
		resume_args = resume_args,
		sampler = "ame"
	)
	patch <- function(f) { f$call <- mc; f }
	if (K == 0L) return(.lame_chain_unsettled(patch(fit), spec, list(moving$text), moving$text, 0L))
	prev <- fit["start_vals"]
	first_moving <- moving$text
	rm(list = "fit", envir = env)
	rm(fit, moving)
	run_block <- function(prev, k, seed_k, max_seconds_k) {
		a <- call_args
		a$start_vals <- prev$start_vals
		a$burn <- 0L
		a$seed <- seed_k
		do.call(fun, a)
	}
	.lame_chain_extend(prev, list(first_moving), spec, run_block, patch)
}

# fit$auto_extend$moving of a multi-chain run stopped at max_seconds before the chain comparison
.lame_chain_stopped_text <- "the run stopped at max_seconds before the chains were compared"

# one line for print() and summary() of a fit whose chain had not settled
.lame_chain_unsettled_line <- function(rec) {
	if (!is.list(rec) || !isFALSE(rec$settled)) return(NULL)
	mv <- rec$moving
	if (length(mv) && all(mv == .lame_chain_stopped_text))
		return("Not compared: the run stopped at max_seconds before the chains were compared; continue them with lame_resume(fit, nscan = ).")
	if (length(mv) && all(grepl("needed to compare the chains", mv, fixed = TRUE)))
		return("Not compared: the chains hold too few effective draws on some quantities (fit$auto_extend$moving); continue them with lame_resume(fit, nscan = ).")
	"Not settled: the chain was still moving when the run ended; inspect the traces (fit$auto_extend$moving lists the quantities) or run longer."
}

# print() line for a fit whose chain was extended or pooled
.lame_chain_print_line <- function(rec, fit = NULL) {
	out <- character(0)
	if (!is.null(fit) && isTRUE(fit$is_combined) && !is.null(fit$chains)) {
		rh <- fit$rhat
		top <- if (is.data.frame(rh) && any(!is.na(rh$rhat))) which.max(rh$rhat) else integer(0)
		thr <- if (length(top) && !is.null(rh$threshold)) rh$threshold[top] else NA_real_
		verdict <- if (length(top)) paste0(
			"; largest R-hat of the monitored set ",
			formatC(rh$rhat[top], digits = 3, format = "f"),
			" (",
			rh$parameter[top],
			if (is.finite(thr)) paste0(", threshold ", formatC(thr, digits = 3, format = "f")) else "",
			")"
		) else if (is.data.frame(rh)) {
			n_per <- length(fit$chain_indicator) / fit$chains
			paste0(
				"; the chains were not compared",
				if (isTRUE(fit$terminated_early)) " (the run stopped early)"
				else if (n_per > 0 && n_per < .lame_chain_gate_min_draws) {
					paste0(" (fewer than ", .lame_chain_gate_min_draws, " stored draws per chain)")
				} else ""
			)
		} else ""
		out <- paste0(fit$chains, " chains (seeds ", paste(fit$chain_seeds, collapse = ", "), ")", verdict, ".")
	}
	if (is.list(rec) && isTRUE(rec$extensions > 0L)) {
		out <- c(
			out,
			paste0(
				"The chains were extended ",
				rec$extensions,
				if (rec$extensions == 1L) " time" else " times",
				" (",
				format(rec$discarded_sweeps, big.mark = ","),
				" sweeps of draws discarded); not settled: ",
				paste(unique(sub(" .*", "", sub("^chain [0-9]+: ", "", unlist(rec$triggers)))), collapse = ", "),
				"."
			)
		)
	}
	out <- c(out, .lame_chain_unsettled_line(rec))
	if (length(out) == 0L) NULL else paste(out, collapse = " ")
}

# chain policy for sampler = "tempered"

# the tempered sampler continues exactly from its checkpoint, so a flagged chain resumes it for
# another nscan sweeps
.lame_chain_policy_tempered <- function(fit, e, args) {
	ctx <- e$.chain_ctx
	if (isTRUE(ctx$block)) return(fit)
	K <- as.integer(ctx$K)
	nscan <- args$nscan
	moving <- .lame_chain_moving(fit)
	if (nrow(moving) == 0L) {
		fit$auto_extend <- .lame_chain_record(K)
		return(fit)
	}
	meta <- fit[intersect(
		c("call", "refit_options", "refit_data", "seed", "burn", "nscan", "odens", "checkpoint_path"),
		names(fit)
	)]
	patch <- function(f) {
		for (nm in names(meta)) f[[nm]] <- meta[[nm]]
		f
	}
	spec <- list(
		K = K,
		nscan = nscan,
		seed = 0,
		burn = 0L,
		verbose = isTRUE(args$verbose),
		call_env = e,
		max_seconds = Inf,
		resume_args = ctx$args,
		sampler = "tempered"
	)
	if (K == 0L || !isTRUE(ctx$ok) || is.null(fit$tempered_checkpoint)) {
		return(.lame_chain_unsettled(patch(fit), spec, list(moving$text), moving$text, 0L))
	}
	prev <- fit["tempered_checkpoint"]
	first_moving <- moving$text
	rm(fit, moving)
	run_block <- function(prev, k, seed_k, max_seconds_k) {
		.lame_tempered_resume(prev$tempered_checkpoint, nscan, list(), block = list(mc = ctx$mc, k = k))
	}
	.lame_chain_extend(prev, list(first_moving), spec, run_block, patch)
}

# global summaries per stored draw for the between-chain gate (fit$chain_summary); `uv_shift`,
# the per-period average the reported intercept carries, is removed from U_t G V_t' first

.lame_chain_draw <- function(a, b, U = NULL, V = NULL, G = NULL, uv_shift = NULL) {
	rms <- function(x) sqrt(mean(x^2))
	per <- function(x) if (is.matrix(x)) x else matrix(x, ncol = 1L)
	A <- if (is.null(a)) NULL else per(a)
	B <- if (is.null(b)) NULL else per(b)
	nm <- function(base, TT) if (TT > 1L) paste0(base, "[p", seq_len(TT), "]") else base
	out <- numeric(0)
	if (!is.null(A)) {
		out <- c(
			out,
			stats::setNames(apply(A, 2L, rms), nm("a_rms", ncol(A))),
			stats::setNames(apply(abs(A), 2L, max), nm("a_max", ncol(A)))
		)
	}
	if (!is.null(B)) {
		out <- c(
			out,
			stats::setNames(apply(B, 2L, rms), nm("b_rms", ncol(B))),
			stats::setNames(apply(abs(B), 2L, max), nm("b_max", ncol(B)))
		)
	}
	if (!is.null(U) && !is.null(V) && length(dim(U)) >= 2L && ncol(U) > 0L) {
		dyn <- length(dim(U)) == 3L
		Tu <- if (dyn) dim(U)[3L] else 1L
		uv <- split <- numeric(Tu)
		for (t in seq_len(Tu)) {
			Ut <- if (dyn) matrix(U[, , t], nrow = dim(U)[1L]) else as.matrix(U)
			Vt <- if (dyn) matrix(V[, , t], nrow = dim(V)[1L]) else as.matrix(V)
			M <- if (is.null(G)) Ut else Ut %*% G
			uv[t] <- sqrt(sum(crossprod(M) * crossprod(Vt)) / (nrow(Ut) * nrow(Vt)))
			if (!is.null(uv_shift)) {
				# mean square of the product less c: mean(P^2) - 2 c mean(P) + c^2, mean(P) = ubar' G vbar
				c_t <- uv_shift[t]
				uv[t] <- sqrt(max(uv[t]^2 - 2 * c_t * sum(colMeans(M) * colMeans(Vt)) + c_t^2, 0))
			}
			split[t] <- log(sqrt(sum(Ut^2)) / sqrt(sum(Vt^2)))
		}
		out <- c(out, stats::setNames(uv, nm("uv_rms", Tu)))
		# a symmetric fit has V = U L, so the split follows its gauge U_r -> c U_r, L_r -> L_r / c^2
		out <- c(out, stats::setNames(split, nm("uv_split", Tu)))
	}
	if (!is.null(G)) out <- c(out, g_norm = sqrt(sum(G^2)))
	out
}

# sampler hook at every stored draw; creates the record on the first call (`acc` NULL)
.lame_chain_acc_update <- function(
	acc,
	iter,
	n_draws,
	a,
	b,
	U = NULL,
	V = NULL,
	G = NULL,
	uv_shift = NULL
) {
	if (n_draws < 1L) return(acc)
	v <- tryCatch(.lame_chain_draw(a, b, U, V, G, uv_shift), error = function(e) NULL)
	if (is.null(v)) return(acc)
	if (is.null(acc)) {
		acc <- new.env(parent = emptyenv())
		acc$draws <- matrix(NA_real_, n_draws, length(v), dimnames = list(NULL, names(v)))
		acc$n <- 0L
	}
	if (iter <= nrow(acc$draws) && length(v) == ncol(acc$draws)) {
		acc$draws[iter, ] <- v
		acc$n <- max(acc$n, iter)
	}
	acc
}

# matrix of draws by summaries, kept only for complete runs
.lame_chain_acc_finish <- function(acc) {
	if (is.null(acc) || acc$n < nrow(acc$draws)) return(NULL)
	acc$draws
}
