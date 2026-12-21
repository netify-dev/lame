# The fit record (fit$record): what a fit is a fit of, written the same way by ame(), lame(), ame_als()
# and lame_als() on every route (one chain or several, the tempered sampler, a continued or pooled fit).
# lame_multi() returns one such fit per panel.
#   fit_fn   the function that fitted it ("ame", "lame", "ame_als", "lame_als")
#   method   "mcmc" (a sampler fit) or "als" (a fast fit)
#   model    the model as resolved, the same fields for every fit (.lame_record_model_fields); a field
#            the model does not have is NULL
#   data     the fingerprint (.lame_data_print) of the data as fitted: the network and the design
#   chains   one row per chain the fit holds: seed, burn, nscan, odens (of its call), draws (stored in
#            the fit), next_seed (the seed its continuation starts from) and stopped (ended early);
#            NULL for a fast fit
#   files    the full paths the run wrote to (log_lik_path, checkpoint_path, out_file)
# The functions that compare, pool, refit or continue fits read these through .lame_record(), and the
# fields of a pooled fit that say which chains it holds are written from the record
# (.lame_record_views), by the fit functions and by combine_ame_chains() alike

.lame_record_version <- 1L

.lame_record_model_fields <- c(
	"family", "mode", "symmetric", "intercept", "rvar", "cvar", "nvar", "dcor", "R", "R_row", "R_col",
	"dynamic_uv", "dynamic_uv_kind", "dynamic_ab", "dynamic_beta", "dynamic_beta_kind", "dynamic_beta_pool",
	"dynamic_beta_per_actor", "per_actor_covariate_idx", "per_actor_identifiability", "dynamic_rho",
	"time_index", "period_exposure", "ordinal_cutpoints", "sampler", "g", "prior", "coefficients", "n_time"
)

.lame_record_chain_fields <- c("seed", "burn", "nscan", "odens", "draws", "next_seed", "stopped")

# the number of draws a sampler fit stores
.lame_record_draws <- function(fit) {
	n <- dim(fit[["BETA"]])[1L]
	if (is.null(n)) n <- nrow(fit[["VC"]])
	as.integer(n %||% 0L)
}

# the model of a fit as resolved: the fields the fit holds, and in `extra` those it does not hold under
# their own name (resolved by the fit function, or read from the saved arguments of an earlier build)
.lame_record_model <- function(fit, extra = list(), method = "mcmc") {
	f <- unclass(fit)
	got <- function(k) if (k %in% names(extra)) extra[[k]] else f[[k]]
	# an argument still holding its choices is the first of them (match.arg)
	one <- function(v) if (is.character(v) && length(v) > 1L) v[1L] else v
	# a switch the fit does not have is NULL, not off
	flag <- function(k) {
		v <- got(k)
		if (is.null(v)) NULL else isTRUE(v)
	}
	family <- one(got("family"))
	mode <- one(got("mode")) %||% "unipartite"
	bip <- identical(mode, "bipartite")
	sym <- isTRUE(got("symmetric"))
	per_actor <- got("dynamic_beta_per_actor")
	beta <- f[["BETA"]]
	kind_beta <- f[["dynamic_beta_kind_by_block"]] %||% f[["dynamic_beta_kind"]]
	model <- list(
		family = family,
		mode = mode,
		symmetric = sym,
		intercept = flag("intercept"),
		rvar = flag("rvar"),
		cvar = flag("cvar"),
		nvar = if (sym) flag("nvar"),
		dcor = flag("dcor"),
		R = got("R"),
		R_row = if (bip) got("R_row"),
		R_col = if (bip) got("R_col"),
		dynamic_uv = flag("dynamic_uv"),
		dynamic_uv_kind = if (isTRUE(got("dynamic_uv"))) one(f[["dynamic_uv_kind"]]),
		dynamic_ab = flag("dynamic_ab"),
		dynamic_beta = got("dynamic_beta") %||% FALSE,
		dynamic_beta_kind = kind_beta,
		dynamic_beta_pool = if (!is.null(kind_beta)) one(got("dynamic_beta_pool")),
		dynamic_beta_per_actor = per_actor,
		per_actor_covariate_idx = if (!is.null(per_actor)) got("per_actor_covariate_idx"),
		per_actor_identifiability = if (!is.null(per_actor)) one(got("per_actor_identifiability")),
		dynamic_rho = flag("dynamic_rho"),
		time_index = got("time_index"),
		period_exposure = got("period_exposure"),
		ordinal_cutpoints = if (identical(family, "ordinal")) one(got("ordinal_cutpoints")),
		sampler = if (identical(method, "mcmc")) one(got("sampler")) %||% "gibbs",
		g = got("g"),
		prior = got("prior"),
		coefficients = if ("coefficients" %in% names(extra)) extra[["coefficients"]] else if (length(dim(beta)) == 3L) dimnames(beta)[[2L]] else colnames(beta),
		n_time = got("n_time")
	)
	model[.lame_record_model_fields]
}

# the fingerprint of the data a fit was fitted to: the network and the design as the fit holds them
.lame_record_data <- function(fit) {
	f <- unclass(fit)
	if (is.null(f[["Y"]])) return(NULL)
	tryCatch(
		.lame_data_print(list(Y = f[["Y"]], X = f[["X"]] %||% f[["Xlist"]])),
		error = .lame_halt_through(function(e) NULL)
	)
}

# the chain a one-chain sampler fit holds; `run` is the seed, burn-in, length and thinning of its call
.lame_record_chain <- function(fit, run) {
	num <- function(v) if (is.numeric(v) && length(v) == 1L) as.numeric(v) else NA_real_
	seed <- num(run$seed); burn <- num(run$burn); nscan <- num(run$nscan)
	next_seed <- num(fit[["auto_extend"]][["next_seed"]])
	if (!is.finite(next_seed)) next_seed <- seed + (if (is.finite(burn)) burn else 0) + (if (is.finite(nscan)) nscan else 0)
	data.frame(
		seed = seed, burn = burn, nscan = nscan, odens = num(run$odens), draws = .lame_record_draws(fit),
		next_seed = next_seed, stopped = isTRUE(fit[["terminated_early"]])
	)
}

# the chain of a one-chain fit as it ended: the draws the fit stores, the seed its continuation starts
# from and whether it ended early (after the chain policy, which may have replaced the first block)
.lame_record_refresh <- function(fit) {
	ch <- fit[["record"]][["chains"]]
	if (!is.data.frame(ch) || nrow(ch) != 1L) return(fit)
	ch$draws <- .lame_record_draws(fit)
	nxt <- fit[["auto_extend"]][["next_seed"]]
	if (is.numeric(nxt) && length(nxt) == 1L && is.finite(nxt)) ch$next_seed <- as.numeric(nxt)
	ch$stopped <- isTRUE(fit[["terminated_early"]])
	fit[["record"]][["chains"]] <- ch
	fit
}

# the full paths a run wrote to; a path not asked for is left out
.lame_record_files <- function(files) {
	keep <- vapply(files, function(p) is.character(p) && length(p) >= 1L && !anyNA(p) && all(nzchar(p)), logical(1))
	lapply(files[keep], function(p) unique(as.character(p)))
}

# the record of a fit, written at the end of its fit function
.lame_record_write <- function(fit, fit_fn, method = "mcmc", extra = list(), run = list(), files = list()) {
	fit[["record"]] <- list(
		version = .lame_record_version,
		fit_fn = fit_fn,
		method = method,
		model = .lame_record_model(fit, extra, method),
		data = .lame_record_data(fit),
		chains = if (identical(method, "mcmc")) .lame_record_chain(fit, run),
		files = .lame_record_files(files)
	)
	fit
}

# the record of a fast fit (ame_als(), lame_als() and the fast route of ame() and lame()): the fast route
# always fits an intercept and the additive effects, and names its coefficients in fit$coefficients
.lame_record_fast <- function(fit, dcor = NULL, prior = NULL) {
	f <- unclass(fit)
	vals <- f[["call_values"]]
	if (!is.list(vals)) vals <- list()
	if (is.null(dcor)) dcor <- vals[["dcor"]] %||% !isTRUE(f[["symmetric"]])
	.lame_record_write(
		fit, if (inherits(fit, "lame_als")) "lame_als" else "ame_als", "als",
		extra = list(
			intercept = TRUE, rvar = TRUE, cvar = TRUE, nvar = TRUE, dcor = isTRUE(dcor), prior = prior %||% vals[["prior"]] %||% list(),
			coefficients = names(f[["coefficients"]])
		)
	)
}

# the record of any fit: its own, or for a fit saved by an earlier build the same record read from the
# fields and saved arguments that fit holds (marked `derived`: what such a fit does not say is not known)
.lame_record <- function(fit) {
	rec <- unclass(fit)[["record"]]
	if (is.list(rec) && identical(rec[["version"]], .lame_record_version)) return(rec)
	f <- unclass(fit)
	if (inherits(fit, "ame_als")) {
		out <- .lame_record_fast(fit)[["record"]]
		out$derived <- TRUE
		return(out)
	}
	saved <- f[["refit_options"]]
	if (!is.list(saved) || !length(saved)) saved <- f[["call_values"]]
	if (!is.list(saved)) saved <- list()
	fit_fn <- if (inherits(fit, "lame")) "lame" else "ame"
	extra <- saved[intersect(
		c("nvar", "R_row", "R_col", "intercept", "dynamic_beta_per_actor", "per_actor_covariate_idx",
			"per_actor_identifiability", "sampler"),
		names(saved)
	)]
	out <- .lame_record_write(
		fit, fit_fn, "mcmc", extra,
		run = saved[intersect(c("seed", "burn", "nscan", "odens"), names(saved))],
		files = f[intersect(c("log_lik_path", "checkpoint_path", "out_file"), names(f))]
	)[["record"]]
	# a pooled fit of an earlier build: one row per chain, from the fields that named its chains
	seeds <- f[["chain_seeds"]]
	if (isTRUE(f[["is_combined"]])) {
		k <- as.integer(f[["chains"]] %||% f[["n_chains"]] %||% length(seeds))
		ch <- out$chains[rep(1L, k), , drop = FALSE]
		rownames(ch) <- NULL
		ind <- f[["chain_indicator"]]
		ch$draws <- if (length(ind)) tabulate(ind, k) else as.integer(rep(out$chains$draws / k, k))
		ch$seed <- if (length(seeds) == k) as.numeric(seeds) else NA_real_
		nxt <- f[["auto_extend"]][["next_seeds"]]
		ch$next_seed <- if (length(nxt) == k) as.numeric(nxt) else ch$seed + ifelse(is.na(ch$burn), 0, ch$burn) + ifelse(is.na(ch$nscan), 0, ch$nscan)
		out$chains <- ch
	}
	out$derived <- TRUE
	out
}

# what the records of two fits differ in: the names of the model fields, "class" for fits of different
# functions and "data" for other data. Empty when they are chains of one model on the same data. What a
# record read from a fit of an earlier build does not say is not compared
.lame_record_differs <- function(a, b) {
	loose <- isTRUE(a[["derived"]]) || isTRUE(b[["derived"]])
	same <- function(x, y) {
		if (loose && (is.null(x) || is.null(y))) return(TRUE)
		identical(x, y) || isTRUE(all.equal(x, y, tolerance = 0))
	}
	fields <- .lame_record_model_fields
	differs <- c(
		if (!identical(a[["fit_fn"]], b[["fit_fn"]]) || !identical(a[["method"]], b[["method"]])) "class",
		fields[!vapply(fields, function(k) same(a[["model"]][[k]], b[["model"]][[k]]), logical(1))],
		if (!((loose && (is.null(a[["data"]]) || is.null(b[["data"]]))) || .lame_same_print(a[["data"]], b[["data"]]))) "data"
	)
	# the defaults of g and of the prior are computed from the data: other data are named alone
	if ("data" %in% differs) differs <- setdiff(differs, c("g", "prior"))
	differs
}

# the record of fits pooled into one: the model and data of the first, every chain of every fit in the
# order of the fits, and the files of them all
.lame_record_pool <- function(records) {
	out <- records[[1L]]
	out$chains <- do.call(rbind, lapply(records, function(r) r[["chains"]][, .lame_record_chain_fields, drop = FALSE]))
	rownames(out$chains) <- NULL
	keys <- unique(unlist(lapply(records, function(r) names(r[["files"]]))))
	out$files <- stats::setNames(lapply(keys, function(k) unique(unlist(lapply(records, function(r) r[["files"]][[k]])))), keys)
	if (any(vapply(records, function(r) isTRUE(r[["derived"]]), logical(1)))) out$derived <- TRUE
	out
}

# the fields of a pooled fit that say which chains it holds, written from its record: the number of
# chains, their seeds, the chain of each stored draw, and whether one of them ended early
.lame_record_views <- function(fit) {
	ch <- fit[["record"]][["chains"]]
	if (!is.data.frame(ch) || nrow(ch) < 2L) return(fit)
	fit[["n_chains"]] <- nrow(ch)
	fit[["chains"]] <- nrow(ch)
	fit[["chain_seeds"]] <- ch$seed
	fit[["chain_indicator"]] <- rep(seq_len(nrow(ch)), ch$draws)
	fit[["is_combined"]] <- TRUE
	fit[["terminated_early"]] <- any(ch$stopped)
	fit
}

# the draws of every chain a list of fits holds: `get` reads the draws (rows) of one fit, and a fit that
# pools several chains is taken apart by its record
.lame_record_split <- function(chain_list, get) {
	out <- list()
	for (f in chain_list) {
		x <- get(f)
		draws <- .lame_record(f)[["chains"]][["draws"]]
		n <- dim(x)[1L] %||% length(x)
		if (length(draws) < 2L || sum(draws) != n) {
			out[[length(out) + 1L]] <- x
			next
		}
		ends <- cumsum(draws)
		for (j in seq_along(draws)) {
			rows <- seq.int(ends[j] - draws[j] + 1L, length.out = draws[j])
			out[[length(out) + 1L]] <- if (length(dim(x)) == 3L) x[rows, , , drop = FALSE] else if (length(dim(x)) == 2L) x[rows, , drop = FALSE] else x[rows]
		}
	}
	out
}

# the state every chain of a list of fits stopped in, NULL when one of them does not hold its state
.lame_record_states <- function(chain_list) {
	states <- lapply(chain_list, function(f) {
		if (!is.null(f[["chain_start_vals"]])) return(f[["chain_start_vals"]])
		if (nrow(.lame_record(f)[["chains"]] %||% data.frame()) > 1L) return(NULL)
		st <- .lame_chain_state(f)
		if (is.null(st)) NULL else list(st)
	})
	if (any(vapply(states, is.null, logical(1)))) return(NULL)
	unlist(states, recursive = FALSE)
}

# a record is well formed: the checks the test suite runs on the fit of every model state
.lame_record_check <- function(fit) {
	rec <- unclass(fit)[["record"]]
	bad <- character(0)
	if (!is.list(rec)) return("no record")
	if (!identical(names(rec)[1:7], c("version", "fit_fn", "method", "model", "data", "chains", "files"))) bad <- c(bad, "fields")
	if (!identical(names(rec$model), .lame_record_model_fields)) bad <- c(bad, "model fields")
	if (!rec$method %in% c("mcmc", "als")) bad <- c(bad, "method")
	if (identical(rec$method, "mcmc")) {
		ch <- rec$chains
		if (!is.data.frame(ch) || !identical(names(ch), .lame_record_chain_fields) || nrow(ch) < 1L) {
			bad <- c(bad, "chains")
		} else {
			if (sum(ch$draws) != .lame_record_draws(fit)) bad <- c(bad, "draws")
			if (nrow(ch) > 1L) {
				if (!identical(unclass(fit)[["chains"]], nrow(ch)) || !identical(unclass(fit)[["n_chains"]], nrow(ch))) bad <- c(bad, "chain count")
				if (!identical(as.numeric(unclass(fit)[["chain_seeds"]]), as.numeric(ch$seed))) bad <- c(bad, "chain seeds")
				if (!identical(unclass(fit)[["chain_indicator"]], rep(seq_len(nrow(ch)), ch$draws))) bad <- c(bad, "chain indicator")
			}
		}
	} else if (!is.null(rec$chains)) bad <- c(bad, "chains of a fast fit")
	if (!is.null(unclass(fit)[["Y"]]) && !.lame_same_print(rec$data, .lame_record_data(fit))) bad <- c(bad, "data")
	bad
}
