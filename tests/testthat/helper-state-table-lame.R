# the states, methods and refusals of the state table of lame() sampler fits of panels
# (helper-state-table.R gives the mechanics, helper-lame-data.R the panels)

# conditions the fitting calls are documented to give (see the states that list them)
lm_cond_dropped = "with no observed cell( in any period)? left out of the fit|The list is in"
lm_cond_one_side = "observed only as"
lm_cond_unsettled = "had not settled"
# messages that tell the reader what the output shows, each documented on the help page named
lm_cond_panels = "No additive effects available|No multiplicative effects to plot|No usable posterior-predictive GOF draws|the trace panel is skipped|No plots generated" # plot.lame details
lm_cond_uv_period = "Detected dynamic UV effects|Using last time point|Using time-averaged positions" # uv_plot, time_point
lm_cond_ab_shown = "Showing 10 actors with largest|Showing top 5 and bottom 5 actors" # ab_plot, show_actors
# plot.lame() draws the figures of uv_plot() and ab_plot(), with the messages of each
lm_cond_plot = c(lm_cond_panels, lm_cond_uv_period, lm_cond_ab_shown)
lm_cond_snap_summary = "No snap-indicator draws were kept" # snap_index_draws, description
lm_cond_sd_na = "posterior_sd.*NA.*because U/V draws were not saved|displayed once per session|nearly equal strength" # latent_positions (ame lane)
lm_cond_cov_na = "had a missing covariate and is treated as unobserved|estimated from the complete dyads" # lame, Xdyad (ame lane)
lm_cond_mutual = "mutual dyads (per period|in total)|rests largely on its prior" # lame, dcor (a refit on fewer periods)
lm_cond_one_period = "defined in fewer than two observed periods" # gof_temporal on a panel with one observed period

# data without names, and a fit of them with the package's default number of chains (the suite sets
# one, setup-chains.R) by a call that names the data, so update() and lame_resume() look them up again
stt_lm_nodim = local({
	d = lm_data("normal", dimnames = FALSE); d$Y = unname(d$Y); d$Xdyad = unname(d$Xdyad)
	b = lm_data("binary", mode = "bipartite", dimnames = FALSE); b$Y = unname(b$Y); b$Xdyad = unname(b$Xdyad)
	list(nrm = d, bip = b)
})
stt_lm_default_state = function(name, key, ...) {
	d = stt_lm_nodim[[key]]
	extra = list(...)
	cl = bquote(lame(stt_lm_nodim[[.(key)]]$Y, Xdyad = stt_lm_nodim[[.(key)]]$Xdyad, family = .(d$family), mode = .(d$mode),
		burn = 20L, nscan = 100L, odens = 5L, verbose = FALSE, plot = FALSE))
	cl[names(extra)] = extra
	stt_state(name, build = function() withr::with_options(list(lame.chains = NULL), eval(cl)),
		in_state = function(f) identical(as.integer(f$n_chains), 2L) && !any(grepl("dimnames", names(unlist(f$data_print$Y)))),
		props = list(data = d))
}

# a state whose data and fit come from lm_data() and lm_fit()
lm_state = function(name, data, ..., in_state = function(fit) TRUE, conditions = character(0), build = NULL) {
	args = list(...)
	if (is.null(build)) build = function() do.call(lm_fit, c(list(data), args))
	stt_state(name, build = build, in_state = in_state, props = list(data = data), conditions = conditions)
}

lm_has = function(f, nm) !is.null(f[[nm]])
lm_is_fit = function(f) inherits(f, "lame") && !inherits(f, "lame_dynamic_als")

lm_states_cache = NULL

stt_states_lame = function() {
	if (!is.null(lm_states_cache)) return(lm_states_cache)
	dn = lm_data("normal")
	dnr = lm_data("normal", xrow = TRUE, xcol = TRUE)
	db = lm_data("binary", n = 16L)
	do = lm_data("ordinal")
	dp = lm_data("poisson")
	dns = lm_data("normal", symmetric = TRUE)
	dbs = lm_data("binary", symmetric = TRUE, n = 14L, xrow = TRUE)
	dbt = lm_data("binary", symmetric = TRUE, n = 14L)
	dps = lm_data("poisson", symmetric = TRUE)
	dnb = lm_data("normal", mode = "bipartite")
	dbb = lm_data("binary", mode = "bipartite", n = 14L, n_col = 12L)
	dpb = lm_data("poisson", mode = "bipartite")
	dob = lm_data("ordinal", mode = "bipartite")
	dsq = lm_data("normal", mode = "bipartite", n = 10L, n_col = 10L)
	dn4 = lm_data("normal", n_time = 4L)
	db4 = lm_data("binary", n_time = 4L, n = 14L)

	# data shapes
	comp = lm_data("normal", xrow = TRUE)
	comp$Y$t1 = comp$Y$t1[-11, -11]; comp$Xdyad$t1 = comp$Xdyad$t1[-11, -11, , drop = FALSE]; comp$Xrow$t1 = comp$Xrow$t1[-11, , drop = FALSE]
	for (t in c("t2", "t3")) {
		comp$Y[[t]] = comp$Y[[t]][-12, -12]; comp$Xdyad[[t]] = comp$Xdyad[[t]][-12, -12, , drop = FALSE]
		comp$Xrow[[t]] = comp$Xrow[[t]][-12, , drop = FALSE]
	}
	one = lm_data("binary", n = 14L)
	for (t in c("t1", "t3")) { one$Y[[t]] = one$Y[[t]][-14, -14]; one$Xdyad[[t]] = one$Xdyad[[t]][-14, -14, , drop = FALSE] }
	empty = lm_data("normal")
	for (t in names(empty$Y)) { empty$Y[[t]]["a07", ] = NA; empty$Y[[t]][, "a07"] = NA }
	nonresp = lm_data("binary", n = 14L)
	for (t in names(nonresp$Y)) nonresp$Y[[t]]["a03", ] = NA
	nonrec = lm_data("normal")
	for (t in names(nonrec$Y)) nonrec$Y[[t]][, "a04"] = NA
	notie = lm_data("binary", n = 14L)
	notie$Y$t2[] = 0; diag(notie$Y$t2) = NA
	# an ordinal panel whose second period has no observed cell
	ordempty = lm_data("ordinal")
	ordempty$Y$t2[] = NA
	# periods without an observed cell at every position (round 7, R34)
	emp_first = lm_data("binary", n = 14L, n_time = 4L); emp_first$Y$t1[] = NA
	emp_two = lm_data("normal", mode = "bipartite", n_time = 4L); emp_two$Y$t1[] = NA; emp_two$Y$t3[] = NA
	emp_most = lm_data("poisson", n_time = 4L); for (t in c("t1", "t2", "t4")) emp_most$Y[[t]][] = NA
	emp_last = lm_data("binary", n = 14L, n_time = 4L); emp_last$Y$t4[] = NA
	emp_ord = lm_data("ordinal", mode = "bipartite", n_time = 4L); emp_ord$Y$t1[] = NA
	mar = lm_data("poisson")
	set.seed(5)
	for (t in names(mar$Y)) mar$Y[[t]][sample(which(!is.na(mar$Y[[t]])), 14)] = NA
	mcov = lm_data("normal")
	mcov$Xdyad$t1[2, 5, 1] = NA
	nodim = lm_data("normal", dimnames = FALSE)
	nodim$Y = unname(nodim$Y); nodim$Xdyad = unname(nodim$Xdyad)
	two = lm_data("normal", n_time = 2L)
	oneper = lm_data("ordinal", n_time = 1L, mode = "bipartite")
	none = lm_data("binary", xdyad = FALSE, n = 14L)
	nodeonly = lm_data("normal", xdyad = FALSE, xrow = TRUE, xcol = TRUE)
	nosym = lm_data("normal", symmetric = TRUE, xdyad = FALSE, xrow = TRUE)
	arr = lm_data("normal")
	arr_y = lm_as_array(arr$Y)
	arr_x = array(unlist(arr$Xdyad), c(12, 12, 1, 3), dimnames = list(rownames(arr$Y$t1), rownames(arr$Y$t1), "x1", names(arr$Y)))
	ndrop = lm_data("binary", mode = "bipartite", n = 14L, n_col = 12L)
	for (t in names(ndrop$Y)) ndrop$Y[[t]][, "b03"] = NA
	exp_d = lm_data("poisson")
	# a two-mode panel whose row actors leave in the second period
	compb = lm_data("binary", mode = "bipartite", n = 14L, n_col = 12L)
	compb$Y$t2 = compb$Y$t2[1:10, ]; compb$Xdyad$t2 = compb$Xdyad$t2[1:10, , , drop = FALSE]
	# node covariates, actors given in reverse order, one actor absent from the second period
	rev_comp = lm_data("normal", xrow = TRUE, xcol = TRUE)
	for (t in names(rev_comp$Y)) {
		o = rev(rownames(rev_comp$Y[[t]])); if (t == "t2") o = setdiff(o, "a05")
		rev_comp$Y[[t]] = rev_comp$Y[[t]][o, o]; rev_comp$Xdyad[[t]] = rev_comp$Xdyad[[t]][o, o, , drop = FALSE]
		rev_comp$Xrow[[t]] = rev_comp$Xrow[[t]][o, , drop = FALSE]; rev_comp$Xcol[[t]] = rev_comp$Xcol[[t]][o, , drop = FALSE]
	}
	# a logical network, family not given
	lgl = lm_data("binary", n = 14L)
	lgl$Y = lapply(lgl$Y, function(y) y > 0); lgl$family = NULL
	# unnamed actors, the seventh with no observed cell
	nodrop = nodim
	for (t in seq_along(nodrop$Y)) { nodrop$Y[[t]][7, ] = NA; nodrop$Y[[t]][, 7] = NA }
	ti = lm_data("normal")
	ckpt_path = file.path(tempdir(), "lm_state_ckpt.rds")
	ll_path = file.path(tempdir(), "lm_state_loglik")
	po_none = posterior_options(save_UV = FALSE, save_ab = FALSE)

	st = list(
		# families, modes, ranks: static terms
		lm_state("normal directed, rank 0, one chain", dn),
		lm_state("normal directed, rank 2, two chains", dn, R = 2, chains = 2L,
			in_state = function(f) isTRUE(f[["n_chains"]] == 2L)),
		lm_state("binary directed, rank 1", db, R = 1),
		lm_state("ordinal directed, rank 1", do, R = 1),
		lm_state("ordinal directed, explicit cutpoints", do, R = 1, ordinal_cutpoints = "explicit", intercept = FALSE,
			in_state = function(f) identical(f$ordinal_cutpoints, "explicit")),
		lm_state("poisson directed, rank 1", dp, R = 1),
		lm_state("poisson directed, period exposure", exp_d, R = 0, period_exposure = c(1, 2, 0.5),
			in_state = function(f) !is.null(f[["period_exposure"]]) || !is.null(f$refit_options[["period_exposure"]])),
		lm_state("normal symmetric, rank 2", dns, R = 2),
		lm_state("binary symmetric, rank 1, node covariate", dbs, R = 1),
		lm_state("poisson symmetric, rank 0", dps),
		lm_state("normal bipartite, rank 2", dnb, R_row = 2, R_col = 2),
		lm_state("normal bipartite, ranks 2 and 1", dnb, R_row = 2, R_col = 1),
		lm_state("binary bipartite, rank 1", dbb, R_row = 1, R_col = 1),
		lm_state("poisson bipartite, rank 0", dpb),
		lm_state("ordinal bipartite, rank 1", dob, R_row = 1, R_col = 1),
		lm_state("square two-mode network", dsq, R_row = 1, R_col = 1),
		# dynamic terms
		lm_state("dynamic_ab, normal directed", dn, dynamic_ab = TRUE),
		lm_state("dynamic_ab, binary symmetric", dbs, dynamic_ab = TRUE, R = 1),
		lm_state("dynamic_uv ar1, normal directed, rank 2", dn, R = 2, dynamic_uv = TRUE),
		lm_state("dynamic_uv ar1, binary bipartite", dbb, R_row = 1, R_col = 1, dynamic_uv = TRUE),
		lm_state("dynamic_uv ar1, normal symmetric", dns, R = 1, dynamic_uv = TRUE),
		# rank 2: a rotation of the per-draw positions would change U L U' (procrustes_align, per draw)
		lm_state("dynamic_uv ar1, normal symmetric, rank 2", dns, R = 2, dynamic_uv = TRUE),
		lm_state("dynamic_uv t, normal directed, rank 1", dn, R = 1, dynamic_uv = TRUE, dynamic_uv_kind = "t"),
		lm_state("dynamic_uv snap, binary directed, draws kept", db4, R = 1, dynamic_uv = TRUE, dynamic_uv_kind = "snap",
			keep_snap_draws = "draws", in_state = function(f) !is.null(f[["snap_draws"]])),
		lm_state("dynamic_uv snap, normal symmetric, summary kept", dns, R = 1, dynamic_uv = TRUE, dynamic_uv_kind = "snap",
			keep_snap_draws = "summary"),
		lm_state("dynamic_uv snap, poisson bipartite", dpb, R_row = 1, R_col = 1, dynamic_uv = TRUE, dynamic_uv_kind = "snap",
			keep_snap_draws = "draws"),
		lm_state("dynamic_beta intercept, normal", dn, dynamic_beta = "intercept",
			in_state = function(f) length(dim(f$BETA)) == 3L),
		lm_state("dynamic_beta dyad block, binary", db, dynamic_beta = "dyad",
			in_state = function(f) length(dim(f$BETA)) == 3L),
		lm_state("dynamic_beta row and col blocks, normal", dnr, dynamic_beta = c("row", "col"),
			in_state = function(f) length(dim(f$BETA)) == 3L),
		lm_state("dynamic_beta one named coefficient, rw1", dnr, dynamic_beta = "x1_dyad", dynamic_beta_kind = "rw1",
			in_state = function(f) length(dim(f$BETA)) == 3L),
		lm_state("dynamic_beta all, rw2, poisson", dp, dynamic_beta = TRUE, dynamic_beta_kind = "rw2",
			in_state = function(f) length(dim(f$BETA)) == 3L),
		lm_state("dynamic_beta all, matern32, four periods", dn4, dynamic_beta = TRUE, dynamic_beta_kind = "matern32",
			in_state = function(f) length(dim(f$BETA)) == 3L),
		lm_state("dynamic_beta dyad, bipartite", dnb, dynamic_beta = "dyad", R_row = 1, R_col = 1,
			in_state = function(f) length(dim(f$BETA)) == 3L),
		lm_state("dynamic_beta per actor, row", dn, dynamic_beta_per_actor = "row", per_actor_covariate_idx = 1L,
			in_state = function(f) !is.null(f[["per_actor"]]) || !is.null(f[["THETA_ACTOR"]]) || any(grepl("actor", names(f)))),
		lm_state("dynamic_rho, normal directed", dn, R = 1, dynamic_rho = TRUE, in_state = function(f) !is.null(f[["RHO"]])),
		lm_state("dynamic_rho with dynamic_beta", dn, dynamic_rho = TRUE, dynamic_beta = "dyad", in_state = function(f) !is.null(f[["RHO"]])),
		lm_state("dynamic ab, uv and beta, poisson", dp, R = 1, dynamic_ab = TRUE, dynamic_uv = TRUE, dynamic_beta = "x1_dyad",
			in_state = function(f) isTRUE(f[["dynamic_ab"]]) && isTRUE(f[["dynamic_uv"]]) && length(dim(f$BETA)) == 3L),
		lm_state("dynamic ab and uv, ordinal", do, R = 1, dynamic_ab = TRUE, dynamic_uv = TRUE),
		lm_state("dynamic ab and beta, two chains, binary", db, dynamic_ab = TRUE, dynamic_beta = "dyad", chains = 2L),
		lm_state("dynamic_uv, uneven time_index", ti, R = 1, dynamic_uv = TRUE, dynamic_ab = TRUE, time_index = c(1, 2, 4),
			in_state = function(f) !is.null(f[["time_index"]]) || !is.null(f$refit_options[["time_index"]])),
		# chains, storage and switches
		# either wording is this state: a quantity the chains cannot be compared on may also be drifting
		lm_state("chains returned not compared", db, R = 2, burn = 0L, nscan = 120L, odens = 1L, chains = 2L,
			prior = list(chain_extensions = 0), conditions = c("too few effective draws to be compared", "had not settled when it stopped"),
			in_state = function(f) isFALSE(f[["auto_extend"]]$settled)),
		# the chains of the rounds after the first are handed a spent budget (no clock is read), so the run is
		# stopped by the time limit with its first round complete, and that round is the fit returned
		lm_state("several chains stopped by max_seconds after a complete round", db, build = function() {
			real = lame:::.lame_chain_worker
			testthat::local_mocked_bindings(.lame_chain_worker = function(fun, args) {
				if (isTRUE(attr(args$prior, "lame_chain_block")$k >= 1L)) args$max_seconds = 1e-9
				real(fun, args)
			}, .package = "lame")
			lm_fit(db, R = 1, dynamic_uv = TRUE, burn = 20L, nscan = 240L, odens = 1L, chains = 2L, cores = 1L, max_seconds = 1e6)
		},
			in_state = function(f) isTRUE(f[["terminated_early"]]) && isFALSE(f[["auto_extend"]]$settled) && NROW(f$BETA) == 120L),
		lm_state("chain returned unsettled (drift flag forced)", dn, build = function() {
			flag = function(fit, ...) data.frame(parameter = "intercept", mean_first = 0, mean_last = 1, z = 9, shift = 3,
				text = "intercept (0 to 1)", stringsAsFactors = FALSE)
			testthat::with_mocked_bindings(lm_fit(dn, R = 1, prior = list(chain_extensions = 0)),
				.lame_chain_moving = flag, .package = "lame")
		}, conditions = lm_cond_unsettled, in_state = function(f) isFALSE(f[["auto_extend"]]$settled)),
		lm_state("gof off", dn, R = 1, gof = FALSE),
		lm_state("no draws of effects or positions kept", dn, R = 1, posterior_opts = po_none,
			in_state = function(f) is.null(f[["a_samples"]]) && is.null(f[["U_samples"]])),
		lm_state("dynamic, no draws kept", dn, R = 1, dynamic_uv = TRUE, dynamic_ab = TRUE, posterior_opts = po_none,
			in_state = function(f) is.null(f[["U_draws"]]) && is.null(f[["a_draws"]])),
		lm_state("effects thinned out of step", dn, R = 1, posterior_opts = posterior_options(save_UV = TRUE, save_ab = TRUE, thin_ab = 3, thin_UV = 3)),
		lm_state("log-likelihood kept", db, R = 1, save_log_lik = TRUE, dcor = FALSE, nscan = 400L, odens = 2L,
			in_state = function(f) !is.null(f[["log_lik"]])),
		lm_state("log-likelihood kept, chunked", dn, save_log_lik = "chunked", log_lik_path = ll_path, dcor = FALSE, nscan = 400L, odens = 2L,
			in_state = function(f) !is.null(f[["log_lik_chunks"]])),
		lm_state("log-likelihood kept, symmetric", dbt, R = 1, save_log_lik = TRUE, nscan = 400L, odens = 2L, in_state = function(f) !is.null(f[["log_lik"]])),
		lm_state("log-likelihood kept, directed with dcor", dn, R = 1, save_log_lik = TRUE, in_state = function(f) !is.null(f[["log_lik"]])),
		lm_state("log-likelihood kept, augmented scores", dp, save_log_lik = TRUE, log_lik_method = "augmented",
			in_state = function(f) !is.null(f[["log_lik"]]) && identical(f$log_lik_method, "augmented")),
		lm_state("sender effects off, rank 1", dn, R = 1, rvar = FALSE, in_state = function(f) isFALSE(f$rvar)),
		lm_state("no dyadic correlation, binary", db, R = 1, dcor = FALSE, in_state = function(f) isFALSE(f$dcor)),
		lm_state("dynamic_beta pooled over blocks", dnr, dynamic_beta = c("intercept", "dyad", "row"), dynamic_beta_pool = "both",
			in_state = function(f) identical(f$dynamic_beta_pool, "both")),
		lm_state("call frozen", dn, freeze_call = TRUE, in_state = function(f) !is.null(f[["data_snapshot"]])),
		lm_state("stopped by max_seconds before a draw", dn, burn = 2000000L, nscan = 2000000L, odens = 1000L, max_seconds = 0.2,
			conditions = "elapsed before any draw was stored", in_state = function(f) isTRUE(f[["no_draws_stored"]])),
		# the budget widens until twelve draws are stored (the methods of the table ask for up to ten): a
		# checked build or a busy machine stores fewer per second
		lm_state("stopped by max_seconds with draws", dn, build = function() {
			for (s in c(0.4, 1.6, 6.4, 25.6)) {
				f = lm_fit(dn, R = 1, burn = 0L, nscan = 5000000L, odens = 500L, max_seconds = s)
				if (NROW(f$BETA) >= 12) break
			}
			f
		},
			in_state = function(f) isTRUE(f[["terminated_early"]]) && !isTRUE(f[["no_draws_stored"]]) && NROW(f$BETA) >= 12),
		lm_state("tempered sampler, binary symmetric", dbt, R = 1, sampler = "tempered", dynamic_ab = TRUE, burn = 20L, nscan = 100L,
			odens = 5L, in_state = function(f) identical(f[["sampler"]], "tempered")),
		# covariates
		lm_state("covariates as a period array", arr, build = function() do.call(lame, list(Y = arr_y, Xdyad = arr_x, burn = 20,
			nscan = 100, odens = 5, chains = 1L, verbose = FALSE)), in_state = function(f) is.array(arr_y) && length(dim(arr_x)) == 4L),
		lm_state("no covariates", none, R = 1),
		lm_state("no coefficients (no intercept, no covariates)", none, R = 1, intercept = FALSE, in_state = function(f) NROW(coef(f)) == 0L),
		lm_state("node covariates only", nodeonly),
		lm_state("node covariates only, symmetric", nosym),
		lm_state("no intercept", dn, intercept = FALSE, in_state = function(f) !"intercept" %in% names(coef(f))),
		# starts and wrappers
		lm_state("started from a fast fit", dn, build = function() {
			fa = lame(dn$Y, Xdyad = dn$Xdyad, R = 1, method = "als", verbose = FALSE)
			lm_fit(dn, R = 1, start_vals = als_start_vals(fa))
		}),
		lm_state("started from another fit", dn, build = function() {
			f0 = lm_fit(dn, R = 1)
			lm_fit(dn, R = 1, start_vals = f0$start_vals)
		}),
		lm_state("resumed from a checkpoint", dn, build = function() {
			if (file.exists(ckpt_path)) file.remove(ckpt_path)
			lm_fit(dn, R = 1, checkpoint_path = ckpt_path, checkpoint_every = 20L)
			lame_resume(ckpt_path, nscan_more = 100L)
		}),
		lm_state("continued with lame_resume from the fit", dn, build = function() lame_resume(lm_fit(dn, R = 1), nscan_more = 60L)),
		lm_state("pooled by lame_parallel", db, build = function() lame_parallel(db$Y, Xdyad = db$Xdyad, family = "binary", n_chains = 2,
			cores = 1, nscan = 100, burn = 20, odens = 5, dynamic_beta = "dyad", verbose = FALSE),
			in_state = function(f) inherits(f, "lame") && !is.null(f[["chain_indicator"]])),
		lm_state("two single-chain fits combined", dn, build = function() {
			combine_ame_chains(list(lm_fit(dn, R = 1, seed = 1), lm_fit(dn, R = 1, seed = 2)))
		}, in_state = function(f) inherits(f, "lame") && !is.null(f[["chain_indicator"]]),
			conditions = c("^\\s*$", "convergence diagnostics|Number of chains|Samples per chain|Diagnostics cover|between-chain|effective draws|agree|more")),
		# data shapes
		lm_state("actors enter and leave", comp, R = 1),
		lm_state("actors enter and leave, dynamic_uv snap", comp, R = 1, dynamic_uv = TRUE, dynamic_uv_kind = "snap"),
		lm_state("actor present in one period only", one, R = 1),
		lm_state("actor with no observed cell", empty, R = 1, conditions = lm_cond_dropped,
			in_state = function(f) identical(f[["dropped_actors"]], "a07")),
		lm_state("actor with no observed cell, dynamic", empty, R = 1, dynamic_uv = TRUE, dynamic_ab = TRUE, conditions = lm_cond_dropped,
			in_state = function(f) identical(f[["dropped_actors"]], "a07")),
		lm_state("column actor with no observed cell, bipartite", ndrop, R_row = 1, R_col = 1, conditions = lm_cond_dropped,
			in_state = function(f) identical(f[["dropped_actors"]]$col, "b03")),
		lm_state("non-respondent, row empty", nonresp, R = 1, conditions = lm_cond_one_side),
		lm_state("column empty", nonrec, R = 1, dynamic_ab = TRUE, conditions = lm_cond_one_side),
		lm_state("period with no tie", notie, R = 1),
		lm_state("ordinal, a period with no observed cell", ordempty, R = 1),
		lm_state("binary, first period with no observed cell", emp_first, R = 1),
		lm_state("two-mode normal, periods 1 and 3 with no observed cell", emp_two, R = 1),
		lm_state("poisson, every period but one with no observed cell", emp_most, R = 1, conditions = lm_cond_mutual),
		lm_state("binary, last period with no observed cell, moving effects and positions", emp_last, R = 1, dynamic_ab = TRUE,
			dynamic_uv = TRUE, conditions = lm_cond_mutual),
		lm_state("two-mode ordinal, first period with no observed cell", emp_ord, R = 1),
		lm_state("cells missing at random", mar, R = 1),
		lm_state("missing covariate cell", mcov, R = 1, conditions = lm_cond_cov_na),
		lm_state("no dimnames", nodim, R = 1),
		stt_lm_default_state("no dimnames, two chains by default", "nrm", R = 1),
		stt_lm_default_state("two-mode binary, no dimnames, two chains by default", "bip", R = 1),
		lm_state("two periods only", two, R = 1, dynamic_ab = TRUE),
		lm_state("one period only, ordinal bipartite, rank 2", oneper, R = 2),
		lm_state("two-mode, row actors leave", compb, R_row = 1, R_col = 1),
		lm_state("moving slopes rw1, node covariates, actors in reverse order, one absent", rev_comp, R = 1, dynamic_beta = TRUE,
			dynamic_beta_kind = "rw1", in_state = function(f) length(dim(f$BETA)) == 3L),
		lm_state("logical network, family not given", lgl, R = 1, conditions = "logical network.*binary",
			in_state = function(f) identical(f$family, "binary")),
		lm_state("unnamed actors, one with no observed cell", nodrop, R = 1, conditions = lm_cond_dropped,
			in_state = function(f) identical(f[["dropped_actors"]], "a07")),
		# the other classes of the route
		stt_state("lame_multi fit", build = function() lame_multi(list(db$Y, db$Y), list(db$Xdyad, db$Xdyad), family = "binary",
			R = 0, nscan = 100, burn = 20, odens = 5, verbose = FALSE, chains = 1L),
			in_state = function(f) inherits(f, "lame_multi"), props = list(data = db)),
		stt_state("lame_parallel list of chains", build = function() lame_parallel(db$Y, Xdyad = db$Xdyad, family = "binary", n_chains = 2,
			cores = 1, nscan = 100, burn = 20, odens = 5, dynamic_beta = "dyad", verbose = FALSE, combine_method = "list"),
			in_state = function(f) is.list(f) && !inherits(f, "lame") && length(f) == 2L, props = list(data = db))
	)
	st
}

# ---- what the methods are held to ----

# the data of each period as the user passed it, less the actors the fit left out (fit[["dropped_actors"]])
lm_expect = function(st, fit, cov_na = FALSE) {
	Y = st$props$data$Y
	# data without names take the documented default names (lame help, Y), zero-padded in input order
	if (is.null(dimnames(Y[[1]]))) {
		pad = function(p, k) sprintf("%s%0*d", p, nchar(k), seq_len(k))
		bip = lm_bip(fit)
		Y = lapply(Y, function(y) { dimnames(y) = list(pad(if (bip) "row" else "a", nrow(y)), pad(if (bip) "col" else "a", ncol(y))); y })
	}
	X = st$props$data$Xdyad
	if (cov_na && !is.null(X)) for (t in names(Y)) Y[[t]][rowSums(is.na(X[[t]]), dims = 2L) > 0] = NA
	# the fit holds its actors sorted by name (lame help, Y), whatever order the data gave them in
	Y = lapply(Y, function(y) y[sort(rownames(y)), sort(colnames(y)), drop = FALSE])
	drop = fit[["dropped_actors"]]
	if (is.null(drop)) return(Y)
	lapply(Y, function(y) {
		dr = if (is.list(drop)) drop$row else drop
		dc = if (is.list(drop)) drop$col else drop
		y[!rownames(y) %in% dr, !colnames(y) %in% dc, drop = FALSE]
	})
}
lm_bip = function(fit) identical(fit[["mode"]], "bipartite")
lm_induced_ordinal = function(fit) identical(fit$family, "ordinal") && !identical(fit$ordinal_cutpoints, "explicit")
# a data-induced ordinal prediction is simulated (?predict.lame): one replicate at each of S stored
# draws, against the ten of the fitted values, so the two differ by simulation error of sd about
# sigma = sd(categories) * sqrt(1 / S + 1 / (10 S)) per cell. the mean absolute gap stays under
# 2 * sqrt(2 / pi) * sigma (its expectation is sqrt(2 / pi) * sigma) and the mean signed gap under
# 4 * sigma / sqrt(cells); a shift of 0.1 category fails the second
lm_mc_close = function(a, b, e, fit) {
	k = mapply(function(a, b, y) { k = lm_offdiag(y, lm_bip(fit)) & !is.na(y); (a - b)[k] }, a, b, e, SIMPLIFY = FALSE)
	d = unlist(k); y = unlist(lapply(e, function(y) y[!is.na(y)]))
	s_draws = dim(fit$BETA)[1L]
	sigma = stats::sd(y) * sqrt(1 / s_draws + 1 / (10 * s_draws))
	length(d) > 0L && all(is.finite(d)) && mean(abs(d)) < 2 * sqrt(2 / pi) * sigma && abs(mean(d)) < 4 * sigma / sqrt(length(d))
}
lm_offdiag = function(y, bip) { m = matrix(TRUE, nrow(y), ncol(y)); if (!bip) diag(m) = FALSE; m }

# one matrix per period, named by period, each with the dimensions and dimnames of the data of that period
lm_need_cells = function(v, st, fit, na = c("none", "data", "newdata"), finite = TRUE) {
	na = match.arg(na)
	e = lm_expect(st, fit, cov_na = TRUE)
	bip = lm_bip(fit)
	stt_need(
		"one matrix per period, named by period" = is.list(v) && length(v) == length(e) && identical(names(v), names(e)),
		"dimensions and dimnames of the data" = all(mapply(function(a, b) identical(dim(a), dim(b)) &&
			identical(dimnames(a), dimnames(b)), v, e)),
		"missing where the data are missing" = na != "data" || all(mapply(function(a, b) identical(is.na(a), is.na(b) | !lm_offdiag(b, bip)), v, e)),
		"missing on the diagonal and where a covariate given in newdata is missing, only (simulate.lame help)" = na != "newdata" ||
			all(mapply(function(a, w) identical(unname(is.na(a)), unname(w)), v, lm_newdata_na(st, fit, e))),
		"finite off the diagonal" = !finite || all(mapply(function(a, b, w) all(is.finite(a[lm_offdiag(b, bip) & (na != "data" | !is.na(b)) & (na != "newdata" | !w)])),
			v, e, if (na == "newdata") lm_newdata_na(st, fit, e) else lapply(e, is.na)))
	)
}

# cells of each period with no replicate under newdata = the data's covariates: the diagonal of a
# one-mode network and the cells whose given dyadic covariate is missing
lm_newdata_na = function(st, fit, e) {
	X = st$props$data$Xdyad
	lapply(names(e), function(t) {
		y = e[[t]]; m = !lm_offdiag(y, lm_bip(fit))
		if (is.null(X)) return(m)
		miss = rowSums(is.na(X[[t]]), dims = 2L) > 0
		if (!is.null(rownames(miss)) && !is.null(rownames(y))) miss = miss[rownames(y), colnames(y), drop = FALSE]
		m | unname(miss)
	})
}

# the range of a response-scale value of the family
lm_need_range = function(v, fit) {
	x = unlist(v, use.names = FALSE); x = x[!is.na(x)]
	switch(fit[["family"]],
		binary = stt_need("probabilities in [0, 1]" = all(x >= 0 & x <= 1)),
		poisson = stt_need("counts not negative" = all(x >= 0)),
		ordinal = stt_need("within the categories" = all(x >= min(unlist(fit$Y), na.rm = TRUE) - 1e-8 & x <= max(unlist(fit$Y), na.rm = TRUE) + 1e-8)),
		character(0))
}

# the support of a simulated network of the family
lm_need_support = function(v, fit) {
	x = unlist(v, use.names = FALSE); x = x[!is.na(x)]
	obs = unique(unlist(fit$Y)); obs = obs[!is.na(obs)]
	switch(fit[["family"]],
		binary = stt_need("zero or one" = all(x %in% c(0, 1))),
		poisson = stt_need("counts" = all(x >= 0 & x == round(x))),
		ordinal = stt_need("observed categories" = all(x %in% obs)),
		stt_need("finite" = all(is.finite(x))))
}

# printed text of a call (cli output and cat output), the call's own value invisible
lm_text = function(expr) {
	cli_txt = NULL
	out = utils::capture.output(cli_txt <- cli::cli_fmt(expr))
	c(cli_txt, out)
}

# the coefficients a fit reports, one value each: static ones from coef(), paths averaged over the periods
lm_coef_flat = function(fit) {
	cf = coef(fit)
	if (is.matrix(cf)) cf = rowMeans(cf)
	cf
}

# the number after `name` at the start of a printed line, first such line that has one
lm_printed_number = function(txt, name) {
	esc = gsub("([][().^$*+?{}|\\\\])", "\\\\\\1", name)
	for (ln in grep(paste0("^\\s*", esc, "\\s"), txt, value = TRUE)) {
		tok = strsplit(trimws(sub(paste0("^\\s*", esc), "", ln)), "\\s+")[[1]]
		x = suppressWarnings(as.numeric(tok[1]))
		if (is.finite(x)) return(x)
	}
	NA_real_
}

lm_has_draws = function(f) !isTRUE(f[["no_draws_stored"]])
lm_dyn = function(f) isTRUE(f[["dynamic_uv"]]) || isTRUE(f[["dynamic_ab"]]) || length(dim(f$BETA)) == 3L
lm_rank = function(f) max(c(f$R, f$R_row, f$R_col, 0), na.rm = TRUE)
lm_xdyad = function(f) !is.null(f$refit_data$Xdyad) || !is.null(f$Xdyad)
lm_newdata = function(st) st$props$data$Xdyad

lm_ylist = function(fit) {
	Y = fit$Y
	if (is.list(Y)) return(Y)
	out = lapply(seq_len(dim(Y)[3]), function(t) Y[, , t])
	names(out) = dimnames(Y)[[3]]
	out
}

lm_methods_cache = NULL

# the largest gap between the stored linear predictor EZ and the sum of the reported parts: the intercept
# and each covariate times its coefficient (per period for paths), the effects APM and BPM (per period for
# moving effects), and the product UVPM (per period for moving positions); off the diagonal and over the
# actors of each period. get_fit_object() forms EZ from exactly these posterior means
lm_parts = function(fit, st) {
	d = st$props$data; cf = coef(fit); bip = lm_bip(fit)
	uv = if (!is.null(fit$UVPM)) fit$UVPM else fit$ULUPM
	gap = 0
	for (t in names(d$Y)) {
		y = d$Y[[t]]; rn = rownames(y); cn = colnames(y)
		if (!is.null(fit[["dropped_actors"]])) {
			dr = if (is.list(fit$dropped_actors)) fit$dropped_actors$row else fit$dropped_actors
			dc = if (is.list(fit$dropped_actors)) fit$dropped_actors$col else fit$dropped_actors
			rn = setdiff(rn, dr); cn = setdiff(cn, dc)
		}
		b = if (is.matrix(cf)) cf[, t] else cf
		eta = matrix(0, length(rn), length(cn), dimnames = list(rn, cn))
		for (k in names(b)) {
			base = sub("_(dyad|row|col|node)$", "", k)
			if (k == "intercept") eta = eta + b[[k]]
			else if (grepl("_dyad$", k)) eta = eta + b[[k]] * d$Xdyad[[t]][rn, cn, base]
			else if (grepl("_row$", k)) eta = eta + b[[k]] * d$Xrow[[t]][rn, base]
			else if (grepl("_col$", k)) eta = eta + b[[k]] * matrix(d$Xcol[[t]][cn, base], length(rn), length(cn), byrow = TRUE)
			else if (grepl("_node$", k)) {
				x = if (!is.null(d$Xrow)) d$Xrow[[t]][, base] else d$Xcol[[t]][, base]
				eta = eta + b[[k]] * outer(x[rn], x[cn], "+")
			} else return(Inf)
		}
		ti = match(t, names(d$Y))
		path = function(m, lev) { if (is.null(m)) return(NULL); x = m[, ti]; names(x) = rownames(m) %||% names(lev); x }
		a = if (!is.null(fit[["a_dynamic"]])) path(fit$a_dynamic, fit$APM) else if (is.matrix(fit$APM)) fit$APM[, t] else fit$APM
		bb = if (!is.null(fit[["b_dynamic"]])) path(fit$b_dynamic, fit$BPM) else if (is.matrix(fit$BPM)) fit$BPM[, t] else fit$BPM
		if (isTRUE(fit$symmetric) && is.null(bb)) bb = a
		eta = eta + outer(a[rn], bb[cn], "+")
		u = if (length(dim(uv)) == 3L) uv[, , ti] else uv
		# an unnamed product (see reconstruct_UVPM) is read in the order of the fit's EZ
		if (!is.null(u) && is.null(dimnames(u)) && identical(dim(u), dim(fit$EZ[[t]]))) dimnames(u) = dimnames(fit$EZ[[t]])
		if (!is.null(u)) eta = eta + u[rn, cn]
		ez = fit$EZ[[t]][rn, cn]
		k = lm_offdiag(eta, bip) & is.finite(eta)
		gap = max(gap, abs(eta[k] - ez[k]) / max(1, abs(ez[k])))
	}
	gap
}

# the states on which the argument variants of the plots run (every state runs the default of each plot);
# they cover the families, the modes, each dynamic term and the data shapes the plots branch on
lm_variant_states = c("normal directed, rank 2, two chains", "binary directed, rank 1", "ordinal directed, rank 1",
	"poisson directed, rank 1", "normal symmetric, rank 2", "binary bipartite, rank 1", "normal bipartite, ranks 2 and 1",
	"dynamic_ab, normal directed", "dynamic_ab, binary symmetric", "dynamic_uv ar1, normal directed, rank 2",
	"dynamic_uv ar1, binary bipartite", "dynamic_uv ar1, normal symmetric", "dynamic_uv snap, binary directed, draws kept",
	"dynamic_uv t, normal directed, rank 1", "dynamic_beta row and col blocks, normal", "dynamic_rho, normal directed",
	"dynamic ab, uv and beta, poisson", "actors enter and leave", "actor with no observed cell, dynamic", "dynamic, no draws kept",
	"no dimnames", "two periods only", "chain returned unsettled (drift flag forced)", "gof off", "stopped by max_seconds with draws",
	"pooled by lame_parallel")
lm_cond_rho_beta = "interval for `?rho_beta`? reaches"
lm_cond_interval = "`interval = \"prediction\"` on (family|a data-induced ordinal fit)"

# the odens of the call that made a fit
lm_odens = function(fit) {
	o = fit$call$odens
	if (is.null(o)) o = fit$refit_options$odens
	if (is.null(o)) 25L else as.integer(eval(o))
}

# the value of a call whose documented printed verdict is cli output
lm_value_quiet = function(expr) {
	val = NULL
	cli::cli_fmt(val <- expr)
	val
}

stt_methods_lame = function() {
	if (!is.null(lm_methods_cache)) return(lm_methods_cache)
	A = function(st) lm_is_fit(st$fit) && lm_has_draws(st$fit)
	A0 = function(st) lm_is_fit(st$fit)
	V = function(st) A(st) && st$name %in% lm_variant_states
	cov = function(m, ...) { m$covers = c(...); m }
	m = list(
		# print and summary
		cov(stt_method("print", function(fit, st) lm_text(print(fit)), applies = A0,
			check = function(v, fit, st) stt_need("prints something" = length(v) > 0)), "print.lame"),
		cov(stt_method("print, compact = FALSE", function(fit, st) list(a = lm_text(print(fit, compact = FALSE)), b = lm_text(print(fit))), applies = A0,
			# two or more moving components are printed as one joint table unless compact = FALSE (print.lame help)
			check = function(v, fit, st) {
				n_dyn = sum(isTRUE(fit[["dynamic_uv"]]), isTRUE(fit[["dynamic_ab"]]), length(dim(fit$BETA)) == 3L)
				stt_need("compact acts when two components move" = n_dyn < 2L || !identical(v$a, v$b))
			}), "print.lame"),
		cov(stt_method("$ exact", function(fit, st) stt_exact_dollar(fit), check = stt_exact_dollar_check),
			"$.lame", "$.lame_multi"),
		cov(stt_method("$ exact of the summary", function(fit, st) stt_exact_dollar(stt_summary_or_null(fit)), check = stt_exact_dollar_check),
			"$.summary.lame"),
		cov(stt_method("summary", function(fit, st) summary(fit), applies = A,
			check = function(v, fit, st) stt_need("class summary.lame" = inherits(v, "summary.lame"))), "summary.lame"),
		cov(stt_method("summary printed", function(fit, st) lm_text(print(summary(fit))), applies = A,
			check = function(v, fit, st) {
				cf = lm_coef_flat(fit)
				shown = vapply(names(cf), function(k) lm_printed_number(v, k), numeric(1))
				stt_need("the printed summary shows each coefficient coef() returns" = all(is.finite(shown) & abs(shown - cf) <= 0.0006 + 5e-4 * abs(cf)))
			}), "summary.lame", "print.summary.lame"),
		# coefficients
		cov(stt_method("coef", function(fit, st) coef(fit), applies = A,
			check = function(v, fit, st) {
				nm = if (is.matrix(v)) rownames(v) else names(v)
				held = nm %in% lame:::.lame_coef_withheld(fit, nm)
				vv = if (is.matrix(v)) v[!held, , drop = FALSE] else v[!held]
				stt_need("named, finite but NA where the fit withholds" = length(nm) == NROW(v) && all(nzchar(nm)) && all(is.finite(vv)) &&
						all(is.na(if (is.matrix(v)) v[held, ] else v[held])),
					"coef equals the summary estimates, NA included" = is.matrix(v) || stt_coef_is_summary(v, fit),
					"periods named as the data" = !is.matrix(v) || identical(colnames(v), names(st$props$data$Y)))
			}), "coef.lame"),
		cov(stt_method("vcov", function(fit, st) vcov(fit), applies = A,
			check = function(v, fit, st) {
				cf = coef(fit)
				nm = if (is.matrix(cf)) as.vector(outer(rownames(cf), colnames(cf), function(a, b) paste0(a, "[", b, "]"))) else names(cf)
				stt_need("symmetric" = isSymmetric(unname(v), tol = 1e-10),
					"one row and column per coefficient, in the order of coef()" = identical(rownames(v), nm) && identical(colnames(v), nm),
					"variances not negative" = all(diag(v) >= -1e-12, na.rm = TRUE) && !anyNA(diag(v)),
					"diagonal the squared standard errors of the summary" = is.matrix(cf) || {
						s = summary(fit)$coefficients
						stt_gap(sqrt(diag(v))[rownames(s)], s[, grep("^S", colnames(s))[1]]) < 1e-6
					})
			}), "vcov.lame"),
		cov(stt_method("confint", function(fit, st) confint(fit), applies = A,
			check = function(v, fit, st) {
				cf = coef(fit)
				nm = if (is.matrix(cf)) as.vector(outer(rownames(cf), colnames(cf), function(a, b) paste0(a, "[", b, "]"))) else names(cf)
				stt_need("two columns" = ncol(v) == 2L,
					"one row per coefficient, in the order of coef()" = identical(rownames(v), nm) || identical(sort(rownames(v)), sort(nm)),
					"ends ordered and finite" = all(is.finite(v)) && all(v[, 1] <= v[, 2]))
			}), "confint.lame"),
		cov(stt_method("confint, parm by position", function(fit, st) tryCatch(confint(fit, parm = 1), lame_confint_parm = function(e) e), applies = A,
			check = function(v, fit, st) {
				k = NROW(coef(fit))
				stt_need("the first coefficient, or a refusal naming the positions when there is none (confint.ame help)" =
					if (k == 0L) inherits(v, "lame_confint_parm") else is.matrix(v) && nrow(v) == 1L)
			}), "confint.lame"),
		cov(stt_method("as_draws, coefficients only", function(fit, st) tryCatch(as_draws(fit, include = "beta"), lame_as_draws_empty = function(e) e), applies = A,
			check = function(v, fit, st) stt_need("the coefficient draws, or a refusal when the fit has none (as_draws help)" =
				if (NROW(coef(fit)) == 0L) inherits(v, "lame_as_draws_empty") else inherits(v, "draws") || is.array(v))), "as_draws.lame"),
		cov(stt_method("confint, parm and level", function(fit, st) {
			cf = coef(fit); k = if (is.matrix(cf)) rownames(cf)[1] else names(cf)[1]
			list(a = confint(fit, parm = k, level = 0.9), b = confint(fit, parm = k, level = 0.95))
		}, applies = function(st) A(st) && NROW(coef(st$fit)) > 0L, check = function(v, fit, st) stt_need(
			"same rows at both levels" = identical(rownames(v$a), rownames(v$b)) && nrow(v$a) >= 1L,
			"the 90% interval inside the 95% interval" = all(v$a[, 1] >= v$b[, 1] - 1e-12 & v$a[, 2] <= v$b[, 2] + 1e-12),
			"ends ordered" = all(v$a[, 1] <= v$a[, 2]))), "confint.lame"),
		cov(stt_method("confint, variance components", function(fit, st) confint(fit, parm = c("va", "ve")), applies = A,
			check = function(v, fit, st) stt_need("ends ordered where given" = all(v[, 1] <= v[, 2], na.rm = TRUE))), "confint.lame"),
		cov(stt_method("confint, mu_beta", function(fit, st) confint(fit, parm = "mu_beta"),
			applies = function(st) A(st) && !is.null(st$fit[["MU_BETA"]]),
			check = function(v, fit, st) stt_need("one row per AR(1) path, ordered" = nrow(v) == NCOL(fit[["MU_BETA"]]) && all(v[, 1] <= v[, 2]))), "confint.lame"),
		# fitted values, predictions, residuals
		cov(stt_method("fitted", function(fit, st) fitted(fit), applies = A,
			check = function(v, fit, st) c(lm_need_cells(v, st, fit), lm_need_range(v, fit))), "fitted.lame"),
		cov(stt_method("predict, response", function(fit, st) predict(fit, type = "response"), applies = A,
			check = function(v, fit, st) c(lm_need_cells(v, st, fit), lm_need_range(v, fit),
				stt_need("equals fitted()" = stt_gap(v, fitted(fit)) < 1e-10))), "predict.lame"),
		cov(stt_method("predict, link", function(fit, st) predict(fit, type = "link"), applies = A,
			check = function(v, fit, st) c(lm_need_cells(v, st, fit),
				stt_need("equals the stored linear predictor EZ" = stt_gap(lapply(names(v), function(t) v[[t]][lm_offdiag(v[[t]], lm_bip(fit))]),
					lapply(names(v), function(t) fit$EZ[[t]][rownames(v[[t]]), colnames(v[[t]])][lm_offdiag(v[[t]], lm_bip(fit))])) < 1e-8))), "predict.lame"),
		cov(stt_method("predict, newdata the fitted covariates", function(fit, st) list(a = predict(fit, newdata = lm_newdata(st)), b = predict(fit)),
			applies = function(st) A(st) && !is.null(lm_newdata(st)),
			check = function(v, fit, st) {
				e = lm_expect(st, fit, cov_na = TRUE); bip = lm_bip(fit)
				c(lm_need_cells(v$a, st, fit, finite = FALSE),
					# node covariates not given keep their fitted values; rows and columns in the order of predict()
					stt_need("the actors of predict() in its order" = identical(lapply(v$a, dimnames), lapply(v$b, dimnames))),
					stt_need("finite where the covariates are observed" = all(mapply(function(a, b) all(is.finite(a[lm_offdiag(b, bip) & !is.na(b)])), v$a, e)),
						"equals the prediction without newdata where the covariates are observed" = if (lm_induced_ordinal(fit)) lm_mc_close(v$a, v$b, e, fit) else all(mapply(function(a, b, y) {
							k = lm_offdiag(y, bip) & !is.na(y)
							!any(k) || isTRUE(max(abs(a[k] - b[k])) < 1e-8)
						}, v$a, v$b, e))))
			}), "predict.lame"),
		# decision R14: a list named with the fit's periods is placed by period name; unnamed rows and
		# columns are read on the actors of the data as given (fit$data_print), named ones by name
		cov(stt_method("predict, newdata periods in another order", function(fit, st) {
				x = lm_newdata(st); list(a = predict(fit, newdata = rev(x), type = "link"), b = predict(fit, newdata = x, type = "link"))
			}, applies = function(st) A(st) && !is.null(lm_newdata(st)) && length(lm_newdata(st)) > 1L && !is.null(names(lm_newdata(st))),
			check = function(v, fit, st) stt_need("placed by period name" = isTRUE(all.equal(v$a, v$b)))), "predict.lame"),
		cov(stt_method("predict, newdata without actor names", function(fit, st) {
				x = lm_newdata(st); list(a = predict(fit, newdata = lapply(x, unname), type = "link"), b = predict(fit, newdata = x, type = "link"))
			}, applies = function(st) A(st) && !is.null(lm_newdata(st)) && !is.null(dimnames(lm_newdata(st)[[1L]])[[1L]]),
			check = function(v, fit, st) stt_need("read on the data's actors as given" = isTRUE(all.equal(v$a, v$b)))), "predict.lame"),
		cov(stt_method("simulate, newdata without actor names", function(fit, st) {
				x = lm_newdata(st)
				run = function(nd) tryCatch(simulate(fit, nsim = 1L, seed = 3L, newdata = list(Xdyad = nd))$Y, error = function(e) conditionMessage(e))
				list(a = run(lapply(x, unname)), b = run(x))
			}, applies = function(st) A(st) && !is.null(lm_newdata(st)) && !is.null(dimnames(lm_newdata(st)[[1L]])[[1L]]),
			check = function(v, fit, st) stt_need("the same replicates as named newdata" = isTRUE(all.equal(v$a, v$b)) && !is.character(v$b) || is.character(v$b) && identical(v$a, v$b))), "simulate.lame"),
		cov(stt_method("predict, h = 1", function(fit, st) predict(fit, h = 1L, seed = 1), applies = A, conditions = lm_cond_rho_beta,
			check = function(v, fit, st) {
				e = lm_expect(st, fit); last = e[[length(e)]]
				stt_need("one matrix" = is.list(v) && length(v) == 1L,
					"rows and columns of the actors of the fit" = is.matrix(v[[1]]) && nrow(v[[1]]) >= nrow(last) && !is.null(rownames(v[[1]])) == !is.null(rownames(last)),
					"finite off the diagonal" = all(is.finite(v[[1]][lm_offdiag(v[[1]], lm_bip(fit))])))
			}), "predict.lame"),
		cov(stt_method("predict, h = 2, prediction interval", function(fit, st) predict(fit, h = 2L, interval = "prediction", n_draws = 10, seed = 1),
			conditions = c(lm_cond_rho_beta, lm_cond_interval),
			applies = A, check = function(v, fit, st) stt_need(
				"two periods of lower, median, upper" = is.list(v) && length(v) == 2L && all(vapply(v, function(p) all(c("lower", "median", "upper") %in% names(p)), logical(1))),
				"ends ordered" = all(vapply(v, function(p) all(p$lower <= p$median + 1e-10 & p$median <= p$upper + 1e-10, na.rm = TRUE), logical(1))))),
			"predict.lame"),
		cov(stt_method("predict, h = 1, credible interval", function(fit, st) predict(fit, h = 1L, interval = "credible", seed = 1), conditions = lm_cond_rho_beta,
			applies = A, check = function(v, fit, st) stt_need("ends ordered" = all(v[[1]]$lower <= v[[1]]$upper + 1e-10, na.rm = TRUE))), "predict.lame"),
		cov(stt_method("predict, h = 1, by draw", function(fit, st) predict(fit, h = 1L, by_draw = TRUE, n_draws = 5, seed = 1), conditions = lm_cond_rho_beta,
			applies = A, check = function(v, fit, st) stt_need("[row, col, 1, draw] array" = length(dim(v)) == 4L && dim(v)[3] == 1L && dim(v)[4] == 5L)), "predict.lame"),
		cov(stt_method("linear predictor, the sum of its reported parts", function(fit, st) lm_parts(fit, st),
			applies = function(st) A(st) && !is.null(rownames(st$props$data$Y[[1]])) && is.null(st$fit[["dynamic_beta_per_actor"]]) &&
				!any(grepl("actor", names(st$fit[["dynamic_beta"]] %||% ""))) && !identical(st$fit[["sampler"]], "tempered"),
			check = function(v, fit, st) stt_need("EZ equals intercept + covariates x coef() + APM + BPM + UVPM" = isTRUE(v < 1e-6))),
			"predict.lame", "coef.lame"),
		cov(stt_method("residuals", function(fit, st) residuals(fit), applies = A,
			check = function(v, fit, st) {
				f = fitted(fit); e = lm_expect(st, fit)
				c(lm_need_cells(v, st, fit, na = "data"),
					stt_need("data minus fitted" = stt_gap(lapply(names(v), function(t) v[[t]][!is.na(v[[t]])]),
						lapply(names(v), function(t) (e[[t]] - f[[t]])[!is.na(v[[t]])])) < 1e-8))
			}), "residuals.lame"),
		cov(stt_method("residuals, pearson", function(fit, st) residuals(fit, type = "pearson"), applies = A,
			check = function(v, fit, st) lm_need_cells(v, st, fit, na = "data", finite = FALSE)), "residuals.lame"),
		# simulation
		cov(stt_method("simulate, seeded twice", function(fit, st) list(a = simulate(fit, nsim = 2, seed = 3), b = simulate(fit, nsim = 2, seed = 3)),
			applies = A, check = function(v, fit, st) c(
				stt_need("identical with one seed" = identical(v$a$Y, v$b$Y), "two replicates" = length(v$a$Y) == 2L),
				lm_need_cells(v$a$Y[[1]], st, fit), lm_need_support(v$a$Y, fit))), "simulate.lame"),
		cov(stt_method("simulate, approximate", function(fit, st) simulate(fit, nsim = 2, seed = 3, type = "approximate"),
			applies = A, check = function(v, fit, st) c(lm_need_cells(v$Y[[1]], st, fit), lm_need_support(v$Y, fit))), "simulate.lame"),
		cov(stt_method("simulate, latent kept", function(fit, st) simulate(fit, nsim = 1, seed = 3, return_latent = TRUE),
			applies = A, check = function(v, fit, st) stt_need("latent returned" = !is.null(v$Z) && length(v$Z) == 1L)), "simulate.lame"),
		cov(stt_method("simulate, newdata approximate", function(fit, st) simulate(fit, nsim = 1, seed = 3, type = "approximate",
			newdata = st$props$data[c("Xdyad", "Xrow", "Xcol")]), applies = function(st) A(st) && !is.null(lm_newdata(st)),
			check = function(v, fit, st) c(lm_need_cells(v$Y[[1]], st, fit, na = "newdata"), lm_need_support(v$Y, fit))), "simulate.lame"),
		cov(stt_method("simulate printed and summarised", function(fit, st) {
			s = simulate(fit, nsim = 2, seed = 3, type = "approximate")
			list(p = lm_text(print(s)), s = summary(s))
		}, applies = A), "print.lame.sim", "summary.lame.sim"),
		# plots
		cov(stt_method("plot", function(fit, st) stt_pages_or_word(function() plot(fit)), stt_draws_or_says, applies = A, conditions = lm_cond_plot), "plot.lame"),
		cov(stt_method("plot, trace", function(fit, st) stt_pages_or_word(function() plot(fit, which = 1)), stt_draws_or_says, applies = V, conditions = lm_cond_plot), "plot.lame"),
		cov(stt_method("plot, density", function(fit, st) stt_pages_or_word(function() plot(fit, which = 2)), stt_draws_or_says, applies = V, conditions = lm_cond_plot), "plot.lame"),
		cov(stt_method("plot, gof", function(fit, st) stt_pages_or_word(function() plot(fit, which = 3)), stt_draws_or_says, applies = V, conditions = lm_cond_plot), "plot.lame"),
		cov(stt_method("plot, effects", function(fit, st) stt_pages_or_word(function() plot(fit, which = 4)), stt_draws_or_says, applies = V, conditions = lm_cond_plot), "plot.lame"),
		cov(stt_method("plot, all panels by name", function(fit, st) stt_pages_or_word(function() plot(fit, which = c("trace", "density", "gof", "effects"))), stt_draws_or_says, applies = V, conditions = lm_cond_plot), "plot.lame"),
		cov(stt_method("plot, another argument", function(fit, st) stt_plot_other_argument(fit), applies = A,
			check = function(v, fit, st) stt_need("refused with class lame_plot_argument" = "lame_plot_argument" %in% v)), "plot.lame"),
		cov(stt_method("autoplot, beta", function(fit, st) stt_render(ggplot2::autoplot(fit, which = "beta")), applies = A), "autoplot.lame"),
		cov(stt_method("autoplot, ab", function(fit, st) stt_render(ggplot2::autoplot(fit, which = "ab")),
			applies = function(st) V(st) && isTRUE(st$fit[["dynamic_ab"]])), "autoplot.lame"),
		cov(stt_method("autoplot, uv", function(fit, st) stt_render(ggplot2::autoplot(fit, which = "uv")),
			applies = function(st) V(st) && isTRUE(st$fit[["dynamic_uv"]])), "autoplot.lame"),
		cov(stt_method("trace_plot", function(fit, st) stt_render(trace_plot(fit)), applies = A,
			conditions = "not estimated|left out"), "trace_plot"),
		cov(stt_method("trace_plot, beta", function(fit, st) stt_render(trace_plot(fit, params = "beta")), applies = V), "trace_plot"),
		cov(stt_method("trace_plot, dynamic", function(fit, st) stt_render(trace_plot(fit, params = "dynamic")),
			applies = function(st) V(st) && (lm_dyn(st$fit) || isTRUE(st$fit[["dynamic_rho"]]))), "trace_plot"),
		cov(stt_method("gof_plot", function(fit, st) stt_render(gof_plot(fit)), applies = A), "gof_plot"),
		cov(stt_method("gof_plot, static type", function(fit, st) stt_render(gof_plot(fit, type = "static")), applies = V), "gof_plot"),
		cov(stt_method("ab_plot, sender", function(fit, st) stt_render(ab_plot(fit, effect = "sender")), applies = A), "ab_plot"),
		cov(stt_method("ab_plot, both", function(fit, st) stt_render(ab_plot(fit, effect = "both")), applies = V), "ab_plot"),
		cov(stt_method("ab_plot, receiver", function(fit, st) stt_render(ab_plot(fit, effect = "receiver")), applies = V), "ab_plot"),
		cov(stt_method("ab_plot, receiver, snapshot", function(fit, st) stt_render(ab_plot(fit, effect = "receiver", plot_type = "snapshot")),
			applies = function(st) V(st) && isTRUE(st$fit[["dynamic_ab"]])), "ab_plot"),
		cov(stt_method("ab_plot, trajectory", function(fit, st) stt_render(ab_plot(fit, plot_type = "trajectory")),
			applies = function(st) V(st) && isTRUE(st$fit[["dynamic_ab"]]), conditions = lm_cond_ab_shown), "ab_plot"),
		cov(stt_method("ab_plot, faceted", function(fit, st) stt_render(ab_plot(fit, plot_type = "faceted")),
			applies = function(st) V(st) && isTRUE(st$fit[["dynamic_ab"]])), "ab_plot"),
		cov(stt_method("ab_plot, ribbon", function(fit, st) stt_render(ab_plot(fit, plot_type = "ribbon")),
			applies = function(st) V(st) && isTRUE(st$fit[["dynamic_ab"]]), conditions = lm_cond_ab_shown), "ab_plot"),
		cov(stt_method("ab_plot, first period", function(fit, st) stt_render(ab_plot(fit, time_point = 1)),
			applies = function(st) V(st) && isTRUE(st$fit[["dynamic_ab"]])), "ab_plot"),
		cov(stt_method("ab_plot, average", function(fit, st) stt_render(ab_plot(fit, time_point = "average")),
			applies = function(st) V(st) && isTRUE(st$fit[["dynamic_ab"]])), "ab_plot"),
		cov(stt_method("ab_plot, all periods", function(fit, st) stt_render(ab_plot(fit, time_point = "all")),
			applies = function(st) V(st) && isTRUE(st$fit[["dynamic_ab"]])), "ab_plot"),
		cov(stt_method("uv_plot, circle", function(fit, st) stt_render(uv_plot(fit, layout = "circle")),
			applies = function(st) A(st) && lm_rank(st$fit) > 0, conditions = lm_cond_uv_period), "uv_plot"),
		cov(stt_method("uv_plot, biplot", function(fit, st) stt_render(uv_plot(fit, layout = "biplot")),
			applies = function(st) V(st) && lm_rank(st$fit) > 0, conditions = lm_cond_uv_period), "uv_plot"),
		cov(stt_method("uv_plot, heatmap", function(fit, st) stt_render(uv_plot(fit, layout = "heatmap")),
			applies = function(st) V(st) && lm_rank(st$fit) > 0, conditions = lm_cond_uv_period), "uv_plot"),
		cov(stt_method("uv_plot, trajectory", function(fit, st) stt_render(uv_plot(fit, plot_type = "trajectory")),
			applies = function(st) V(st) && lm_rank(st$fit) > 0 && isTRUE(st$fit[["dynamic_uv"]]), conditions = lm_cond_uv_period), "uv_plot"),
		cov(stt_method("uv_plot, faceted", function(fit, st) stt_render(uv_plot(fit, plot_type = "faceted")),
			applies = function(st) V(st) && lm_rank(st$fit) > 0 && isTRUE(st$fit[["dynamic_uv"]]), conditions = lm_cond_uv_period), "uv_plot"),
		cov(stt_method("uv_plot, first period by index", function(fit, st) stt_render(uv_plot(fit, time_point = 1)),
			applies = function(st) V(st) && lm_rank(st$fit) > 0 && isTRUE(st$fit[["dynamic_uv"]]), conditions = lm_cond_uv_period), "uv_plot"),
		cov(stt_method("uv_plot, average", function(fit, st) stt_render(uv_plot(fit, time_point = "average")),
			applies = function(st) V(st) && lm_rank(st$fit) > 0 && isTRUE(st$fit[["dynamic_uv"]]), conditions = lm_cond_uv_period), "uv_plot"),
		# goodness of fit
		cov(stt_method("gof", function(fit, st) gof(fit, nsim = 5, verbose = FALSE), applies = A,
			check = function(v, fit, st) stt_need("a statistic per column" = is.list(v) || is.matrix(v) || is.data.frame(v))), "gof"),
		cov(stt_method("gof_temporal", function(fit, st) gof_temporal(fit, n_rep = 10, seed = 1), applies = A, conditions = lm_cond_one_period,
			check = function(v, fit, st) stt_need("p-value in [0, 1] or NA when degenerate" = (is.na(v$p_pp) && isTRUE(v$degenerate)) || (v$p_pp >= 0 && v$p_pp <= 1),
				"one statistic per period" = length(v$stat_obs_by_t) == length(st$props$data$Y))), "gof_temporal"),
		cov(stt_method("gof_temporal, reciprocity, printed", function(fit, st) lm_text(print(gof_temporal(fit, stat = "reciprocity", n_rep = 10, seed = 1))),
			applies = function(st) A(st) && !lm_bip(st$fit) && !isTRUE(st$fit[["symmetric"]]), conditions = lm_cond_one_period), "gof_temporal",
			"print.gof_temporal"),
		# positions and effects
		cov(stt_method("latent_positions, align", function(fit, st) tryCatch(latent_positions(fit, align = TRUE), lame_latent_align = function(e) e), applies = A,
			check = function(v, fit, st) stt_need("refused: positions of a lame() fit are aligned when fitted (latent_positions help)" = inherits(v, "lame_latent_align"))), "latent_positions.lame"),
		cov(stt_method("latent_positions", function(fit, st) latent_positions(fit),
			applies = function(st) A(st) && lm_rank(st$fit) > 0,
			check = function(v, fit, st) stt_need(
				"columns actor, dimension, time, value, posterior_sd" = all(c("actor", "dimension", "time", "value", "posterior_sd") %in% names(v)),
				"finite values" = all(is.finite(v$value[!is.na(v$value)])) && any(!is.na(v$value)),
				"sd not negative" = all(v$posterior_sd >= 0, na.rm = TRUE),
				"periods named as the data" = !isTRUE(fit[["dynamic_uv"]]) || setequal(unique(v$time), names(st$props$data$Y))),
			conditions = lm_cond_sd_na), "latent_positions.lame"),
		cov(stt_method("latent_similarity, rows", function(fit, st) {
			if (isTRUE(fit[["dynamic_uv"]])) latent_similarity(fit, "row", time_point = utils::tail(names(st$props$data$Y), 1)) else latent_similarity(fit, "row")
		}, applies = function(st) A(st) && lm_rank(st$fit) > 0,
			check = function(v, fit, st) stt_need("symmetric with actor names" = isSymmetric(unname(v), tol = 1e-8) && !is.null(rownames(v)) || is.null(rownames(fit$Y)),
				"unit diagonal" = all(abs(diag(v) - 1) < 1e-8, na.rm = TRUE))), "latent_similarity"),
		cov(stt_method("latent_similarity, columns", function(fit, st) latent_similarity(fit, "col"),
			applies = function(st) A(st) && lm_rank(st$fit) > 0), "latent_similarity"),
		cov(stt_method("procrustes_align", function(fit, st) procrustes_align(fit),
			applies = function(st) A(st) && lm_rank(st$fit) > 0, conditions = "returned unchanged|static|single"), "procrustes_align"),
		cov(stt_method("procrustes_align, per draw, fit returned", function(fit, st) tryCatch(procrustes_align(fit, per_draw = TRUE, return_fit = TRUE), lame_procrustes_per_draw = function(e) e),
			applies = function(st) A(st) && lm_rank(st$fit) > 0, conditions = "returned unchanged|static|single|falls back|mean-trajectory",
			check = function(v, fit, st) {
				# positions that do not move have no trajectory: per_draw is refused (procrustes_align help)
				if (length(dim(fit[["U"]])) < 3L) return(stt_need("refused: positions that do not move (class lame_procrustes_per_draw)" = inherits(v, "lame_procrustes_per_draw")))
				u0 = fit[["U_draws"]]; u1 = v[["U_full_aligned"]]
				sym = isTRUE(fit[["symmetric"]]) && !lm_bip(fit) && length(dim(u0)) == 4L && !is.null(u1)
				stt_need("a lame fit" = inherits(v, "lame"),
					"a symmetric fit's draws change by column signs only, so U L U' is kept" = !sym || isTRUE(max(abs(abs(u1) - abs(u0)), na.rm = TRUE) < 1e-10))
			}), "procrustes_align"),
		cov(stt_method("reconstruct_EZ", function(fit, st) reconstruct_EZ(fit), applies = A,
			check = function(v, fit, st) stt_need("the stored EZ" = stt_gap(v, fit$EZ) < 1e-8)), "reconstruct_EZ"),
		cov(stt_method("reconstruct_UVPM", function(fit, st) reconstruct_UVPM(fit), applies = function(st) A(st) && lm_rank(st$fit) > 0,
			check = function(v, fit, st) {
				e = lm_expect(st, fit)
				rn = sort(unique(unlist(lapply(e, rownames)))); cn = sort(unique(unlist(lapply(e, colnames))))
				stt_need("rows and columns named by the actors of the fit" = is.null(rn) || (setequal(dimnames(v)[[1]], rn) && setequal(dimnames(v)[[2]], cn)),
					"periods named as the data when the positions move" = length(dim(v)) != 3L || identical(dimnames(v)[[3]], names(e)))
			}), "reconstruct_UVPM"),
		# convergence and storage
		cov(stt_method("compute_mcmc_diagnostics", function(fit, st) lm_value_quiet(compute_mcmc_diagnostics(fit)),
			applies = function(st) A(st) && isTRUE(st$fit[["n_chains"]] >= 2L),
			check = function(v, fit, st) stt_need("rhat per parameter" = length(v$rhat) == length(v$param_names))), "compute_mcmc_diagnostics"),
		cov(stt_method("as_draws", function(fit, st) as_draws(fit), applies = A,
			check = function(v, fit, st) stt_need("one draw per stored iteration" = prod(dim(v)[1:2]) == NROW(fit$BETA) || prod(dim(v)[1:2]) == NROW(fit$VC))), "as_draws.lame"),
		cov(stt_method("as_draws, dynamic blocks", function(fit, st) as_draws(fit, include = c("beta", "vc", if (isTRUE(fit[["dynamic_uv"]])) "rho_uv",
			if (isTRUE(fit[["dynamic_ab"]])) "rho_ab", if (isTRUE(fit[["dynamic_rho"]])) c("rho_path", "ve_path"))),
			applies = function(st) A(st) && (isTRUE(st$fit[["dynamic_uv"]]) || isTRUE(st$fit[["dynamic_ab"]]) || isTRUE(st$fit[["dynamic_rho"]]))), "as_draws.lame"),
		cov(stt_method("tidy", function(fit, st) tidy(fit), applies = A,
			check = function(v, fit, st) {
				cf = coef(fit)
				stt_need("terms in the order of coef()" = if (is.matrix(cf)) setequal(unique(v$term), rownames(cf)) else identical(v$term, as.character(names(cf))),
					"estimates those of coef()" = stt_gap(v$estimate, cf) < 1e-8,
					"intervals ordered" = all(v$conf.low <= v$conf.high),
					"standard errors finite and not negative" = all(is.finite(v$std.error) & v$std.error >= 0))
			}), "tidy.lame"),
		cov(stt_method("tidy, conf.level 0.9", function(fit, st) tidy(fit, conf.level = 0.9), applies = A), "tidy.lame"),
		cov(stt_method("glance", function(fit, st) glance(fit), applies = A0,
			check = function(v, fit, st) stt_need("one row" = nrow(v) == 1L,
				"periods of the data" = v$n_periods == length(st$props$data$Y),
				"nobs that of nobs()" = v$nobs == nobs(fit),
				"stored draws" = v$n_stored == NROW(fit$BETA))), "glance.lame"),
		cov(stt_method("nobs", function(fit, st) nobs(fit), applies = A0,
			check = function(v, fit, st) {
				# observed cells with observed covariates, an undirected dyad once
				e = lm_expect(st, fit, cov_na = TRUE); bip = lm_bip(fit)
				n = sum(vapply(e, function(y) {
					o = !is.na(y) & lm_offdiag(y, bip)
					if (isTRUE(fit[["symmetric"]]) && !bip) sum((o | t(o))[upper.tri(o)]) else sum(o)
				}, numeric(1)))
				stt_need("observed dyads of the data" = v == n)
			}), "nobs.lame"),
		cov(stt_method("logLik", function(fit, st) logLik(fit), applies = A0), "logLik.lame"),
		cov(stt_method("formula", function(fit, st) formula(fit), applies = A0), "formula.lame"),
		cov(stt_method("prior_summary", function(fit, st) lm_text(prior_summary(fit)), applies = A0), "prior_summary.lame"),
		cov(stt_method("read_log_lik", function(fit, st) read_log_lik(fit),
			applies = function(st) A(st) && (!is.null(st$fit[["log_lik"]]) || !is.null(st$fit[["log_lik_chunks"]])),
			check = function(v, fit, st) stt_need("one row per stored draw, one column per observation" = nrow(v) == NROW(fit$BETA) && ncol(v) == nobs(fit),
				"finite" = all(is.finite(v)))), "read_log_lik"),
		cov(stt_method("loo", function(fit, st) loo(fit), applies = function(st) A(st) && (!is.null(st$fit[["log_lik"]]) || !is.null(st$fit[["log_lik_chunks"]])),
			conditions = "Pareto k|pareto_k|p_waic"), "loo.lame"),
		cov(stt_method("waic", function(fit, st) waic(fit), applies = function(st) A(st) && (!is.null(st$fit[["log_lik"]]) || !is.null(st$fit[["log_lik_chunks"]])),
			conditions = "p_waic"), "waic.lame"),
		cov(stt_method("compact_ame", function(fit, st) compact_ame(fit), applies = A0,
			check = function(v, fit, st) stt_need("fitted values kept" = stt_gap(lapply(v$YPM, as.matrix), fit$YPM) < 1e-10)), "compact_ame"),
		# the fit's own refits and forecasts
		cov(stt_method("update, call only", function(fit, st) update(fit, nscan = 40, evaluate = FALSE), applies = A0,
			check = function(v, fit, st) stt_need("a call" = is.call(v))), "update.lame"),
		cov(stt_method("update, refit", function(fit, st) update(fit, nscan = 40, burn = 10, odens = 5, gof = FALSE), applies = A0,
			conditions = c(lm_cond_dropped, lm_cond_one_side, lm_cond_cov_na, lm_cond_mutual),
			check = function(v, fit, st) stt_need("a lame fit" = inherits(v, "lame"))), "update.lame"),
		cov(stt_method("update, the name of Y now holds other data", function(fit, st) stt_update_other_data(fit, nscan = 40, burn = 10, odens = 5, gof = FALSE),
			applies = A0, conditions = c(lm_cond_dropped, lm_cond_one_side, lm_cond_cov_na, lm_cond_mutual, lm_cond_unsettled),
			check = function(v, fit, st) stt_need("refused, or refitted on the stored data (update.ame help)" = stt_update_other_data_ok(v, fit))), "update.lame"),
		cov(stt_method("update, fit made inside a function", function(fit, st) stt_in_function_update(fit), applies = A0,
			conditions = c(lm_cond_dropped, lm_cond_one_side, lm_cond_cov_na, lm_cond_mutual, lm_cond_unsettled,
				"elapsed before any draw was stored", "too few effective draws to be compared"),
			check = function(v, fit, st) stt_in_function_same(v, fit)), "update.lame"),
		cov(stt_method("lame_resume, fit made inside a function", function(fit, st) stt_in_function_resume(fit, nscan_more = 8L * lm_odens(fit), max_seconds = Inf), applies = A0,
			conditions = c(lm_cond_dropped, lm_cond_one_side, lm_cond_unsettled, lm_cond_cov_na, lm_cond_mutual),
			check = function(v, fit, st) stt_need("a lame fit with draws" = inherits(v$value, "lame") && NROW(v$value$BETA) >= 1L)), "lame_resume"),
		cov(stt_method("lame_resume from the fit", function(fit, st) lame_resume(fit, nscan_more = 8L * lm_odens(fit), max_seconds = Inf), applies = A0,
			conditions = c(lm_cond_dropped, lm_cond_one_side, lm_cond_unsettled, lm_cond_cov_na, lm_cond_mutual),
			check = function(v, fit, st) stt_need("a lame fit with draws" = inherits(v, "lame") && NROW(v$BETA) >= 1L)), "lame_resume"),
		cov(stt_method("evaluate_heldout", function(fit, st) {
			e = lm_expect(st, fit); bip = lm_bip(fit)
			mask = lapply(e, function(y) !is.na(y) & lm_offdiag(y, bip))
			fam = if (fit[["family"]] == "ordinal") "normal" else fit[["family"]]
			evaluate_heldout(e, predict(fit, type = "response"), mask, family = fam, fit = fit)
		}, applies = function(st) A(st) && st$fit[["family"]] != "ordinal",
			check = function(v, fit, st) stt_need("one row" = nrow(v) == 1L, "cells counted" = v$n_eval > 0)), "evaluate_heldout"),
		cov(stt_method("lfo, no refit, printed", function(fit, st) lm_text(print(lfo(fit, periods = length(st$props$data$Y), refit = FALSE))),
			applies = A), "lfo", "print.lfo_lame"),
		cov(stt_method("lfo, no refit, plotted", function(fit, st) {
			v = lfo(fit, periods = length(st$props$data$Y), refit = FALSE)
			list(p = plot(v), a = ggplot2::autoplot(v))
		}, applies = A, check = function(v, fit, st) stt_need("the same ggplot" = inherits(v$a, "ggplot") && identical(v$p$data, v$a$data))),
			"plot.lfo_lame", "autoplot.lfo_lame"),
		cov(stt_method("lfo, refit", function(fit, st) lfo(fit, periods = length(st$props$data$Y), refit = TRUE, nscan = 40, burn = 10, odens = 5),
			# a refit on a short window may put the persistence of a moving coefficient at the unit root, which lfo() says
			conditions = c(lm_cond_dropped, lm_cond_one_side, lm_cond_cov_na, lm_cond_mutual, "posterior at the unit root"),
			applies = A, check = function(v, fit, st) stt_need("finite elpd" = is.finite(v$elpd_lfo))), "lfo"),
		# the default periods of a fit with moving terms are those a refit can forecast (lfo help, periods)
		cov(stt_method("lfo, default periods, moving terms", function(fit, st) lfo(fit, nscan = 40, burn = 10, odens = 5),
			conditions = c(lm_cond_dropped, lm_cond_one_side, lm_cond_cov_na, lm_cond_mutual),
			applies = function(st) A(st) && (isTRUE(st$fit[["dynamic_uv"]]) || isTRUE(st$fit[["dynamic_ab"]])) && !isTRUE(st$fit[["dynamic_rho"]]) &&
				length(st$props$data$Y) >= 3L && st$fit$family %in% c("normal", "binary", "poisson"),
			check = function(v, fit, st) stt_need("finite elpd from period 3 on" = is.finite(v$elpd_lfo) && all(v$periods >= 3L))), "lfo"),
		cov(stt_method("forecast_pit, printed and plotted", function(fit, st) {
			y = st$props$data$Y; e = lm_expect(st, fit)
			p = forecast_pit(fit, y_future = e[length(e)], h = 1L, n_draws = 10)
			list(t = lm_text(print(p)), g = plot(p), a = ggplot2::autoplot(p))
		}, applies = A, check = function(v, fit, st) stt_need("plot is the autoplot" = identical(v$g$data, v$a$data))),
			"forecast_pit", "print.forecast_pit", "plot.forecast_pit", "autoplot.forecast_pit"),
		cov(stt_method("detect_change_point", function(fit, st) detect_change_point(fit, n_prior_sims = 200, seed = 1),
			applies = function(st) A(st) && length(dim(st$fit$BETA)) == 3L,
			check = function(v, fit, st) stt_need("bf in [0, 20]" = all(v$bf >= 0 & v$bf <= 20, na.rm = TRUE))), "detect_change_point"),
		cov(stt_method("snap summaries", function(fit, st) {
			nm = dimnames(fit$Y)[[1]]
			list(s = snap_index_summary(fit), d = snap_index_draws(fit), r = snap_rank_summary(fit),
				c = snap_category_summary(fit, groups = list(g1 = nm[1:3], g2 = nm[4:6])))
		}, applies = function(st) A(st) && identical(st$fit[["dynamic_uv_kind"]], "snap"), conditions = lm_cond_snap_summary),
			"snap_index_summary", "snap_index_draws", "snap_rank_summary", "snap_category_summary"),
		cov(stt_method("dynamic_beta_prior_summary", function(fit, st) dynamic_beta_prior_summary(n_periods = length(st$props$data$Y), ndraws = 200, seed = 1),
			applies = function(st) A(st) && length(dim(st$fit$BETA)) == 3L), "dynamic_beta_prior_summary"),
		# round trip
		cov(stt_method("saveRDS and readRDS", function(fit, st) {
			p = tempfile(fileext = ".rds"); saveRDS(fit, p); g = readRDS(p); unlink(p)
			list(print = identical(lm_text(print(fit)), lm_text(print(g))),
				predict = identical(predict(fit), predict(g)),
				simulate = identical(simulate(fit, nsim = 1, seed = 9, type = "approximate")$Y, simulate(g, nsim = 1, seed = 9, type = "approximate")$Y))
		}, applies = A, check = function(v, fit, st) stt_need("print identical" = v$print, "prediction identical" = v$predict,
			"seeded simulation identical" = v$simulate)), "saveRDS"),
		# lame_multi and chain lists
		cov(stt_method("multi: print", function(fit, st) lm_text(print(fit)), applies = function(st) inherits(st$fit, "lame_multi")), "print.lame_multi"),
		# R51: a coefficient the panel fits withhold is NA in confint() and absent from plot()
		cov(stt_method("multi: confint", function(fit, st) confint(fit), applies = function(st) inherits(st$fit, "lame_multi"),
			check = function(v, fit, st) {
				hide = unique(unlist(lapply(fit$fits, function(f) lame:::.lame_coef_withheld(f, rownames(v)))))
				stt_need("a row per shared coefficient" = nrow(v) == NCOL(fit$BETA_joint),
					"withheld rows NA" = all(is.na(v[intersect(hide, rownames(v)), ])),
					"other intervals ordered" = all(v[setdiff(rownames(v), hide), 1] <= v[setdiff(rownames(v), hide), 2]))
			}), "confint.lame_multi"),
		# R150: coef, vcov, summary, tidy and glance give the shared coefficients confint() gives
		cov(stt_method("multi: shared coefficient methods", function(fit, st) list(co = coef(fit), v = vcov(fit), s = summary(fit), ci = confint(fit),
			t = tidy(fit), g = glance(fit), p = lm_text(print(summary(fit)))), applies = function(st) inherits(st$fit, "lame_multi"),
			check = function(v, fit, st) {
				k = NCOL(fit$BETA_joint); tb = v$s$coefficients
				stt_need("a coefficient per shared column" = length(v$co) == k,
					"vcov square, named as the coefficients" = identical(dim(v$v), c(k, k)) && identical(rownames(v$v), names(v$co)),
					"summary table holds coef() and confint()" = isTRUE(all.equal(unname(tb[, "Estimate"]), unname(v$co))) &&
						isTRUE(all.equal(unname(tb[, c("CI_lower", "CI_upper")]), unname(v$ci), check.attributes = FALSE)),
					"tidy holds the summary table" = isTRUE(all.equal(v$t$estimate, unname(v$co))) && isTRUE(all.equal(v$t$conf.low, unname(v$ci[, 1]))),
					"glance has one row with the number of panels" = nrow(v$g) == 1L && identical(as.numeric(v$g$panels), as.numeric(fit$K)),
					"the summary prints its table" = any(grepl("shared coefficients", v$p)))
			}), "coef.lame_multi", "vcov.lame_multi", "summary.lame_multi", "print.summary.lame_multi", "tidy.lame_multi", "glance.lame_multi"),
		# R150: what belongs to one panel is refused with its class and names the panel's fit
		cov(stt_method("multi: per-panel methods refused", function(fit, st) vapply(list(fitted = fitted, residuals = residuals, predict = predict,
			simulate = simulate, latent_positions = latent_positions, logLik = logLik, nobs = nobs, gof = gof),
			function(g) inherits(tryCatch(g(fit), error = function(e) e), "lame_multi_per_panel"), logical(1)),
			applies = function(st) inherits(st$fit, "lame_multi"),
			check = function(v, fit, st) stt_need("each refused, class lame_multi_per_panel" = all(v))),
			"fitted.lame_multi", "residuals.lame_multi", "predict.lame_multi", "simulate.lame_multi", "latent_positions.lame_multi",
			"logLik.lame_multi", "nobs.lame_multi"),
		# R230: the joint draws of the shared coefficients; loo() and waic() belong to one panel
		cov(stt_method("multi: as_draws; loo and waic refused", function(fit, st) list(d = as_draws(fit), c = coef(fit),
			r = vapply(list(loo = loo, waic = waic), function(g) inherits(tryCatch(g(fit), error = function(e) e), "lame_multi_per_panel"), logical(1))),
			applies = function(st) inherits(st$fit, "lame_multi"),
			check = function(v, fit, st) stt_need("one column of draws per shared coefficient" = ncol(v$d) == length(v$c),
				"their means are coef()" = isTRUE(all.equal(unname(colMeans(unclass(v$d)[, , drop = FALSE])), unname(v$c))),
				"loo and waic refused, class lame_multi_per_panel" = all(v$r))),
			"as_draws.lame_multi", "loo.lame_multi", "waic.lame_multi"),
		# R52: plot() and autoplot() give the same ggplot; another argument is refused with its class
		cov(stt_method("multi: plot and autoplot", function(fit, st) list(p = plot(fit), a = ggplot2::autoplot(fit), o = stt_plot_other_argument(fit)),
			applies = function(st) inherits(st$fit, "lame_multi"),
			check = function(v, fit, st) stt_need("the same ggplot" = inherits(v$a, "ggplot") && identical(v$p$data, v$a$data),
				"another argument refused, class lame_plot_argument" = "lame_plot_argument" %in% v$o)),
			"plot.lame_multi", "autoplot.lame_multi"),
		# R49/R51: update() reproduces the fit, from the session or from the arguments it carries; lame_resume() refuses with its class
		cov(stt_method("multi: update", function(fit, st) list(u = update(fit), i = stt_in_function_update(fit),
			r = tryCatch(lame_resume(fit, nscan_more = 10), error = function(e) class(e))),
			applies = function(st) inherits(st$fit, "lame_multi"),
			check = function(v, fit, st) {
				stt_need("update() reproduces the fit" = identical(v$u$BETA_joint, fit$BETA_joint),
					"the fit made inside a function, and its update(), reproduce it" = identical(v$i$inner$BETA_joint, fit$BETA_joint) &&
						identical(v$i$value$BETA_joint, fit$BETA_joint),
					"lame_resume() refused, class lame_resume_not_a_chain" = "lame_resume_not_a_chain" %in% v$r)
			}), "update.lame_multi"),
		cov(stt_method("chain list: diagnostics", function(fit, st) lm_value_quiet(compute_mcmc_diagnostics(fit)),
			applies = function(st) is.list(st$fit) && !inherits(st$fit, "lame") && !inherits(st$fit, "lame_multi"),
			check = function(v, fit, st) stt_need("rhat per parameter" = length(v$rhat) == length(v$param_names))), "compute_mcmc_diagnostics")
	)
	m
}

`%||%` = function(a, b) if (is.null(a)) b else a

# the cells that have no meaning, with the words the user reads; see RESULTS.md for the messages that
# do not name what to call instead
stt_refusals_lame = function() {
	all_st = vapply(stt_states_lame(), `[[`, "", "name")
	sym = c("normal symmetric, rank 2", "binary symmetric, rank 1, node covariate", "poisson symmetric, rank 0",
		"dynamic_ab, binary symmetric", "dynamic_uv ar1, normal symmetric", "dynamic_uv ar1, normal symmetric, rank 2",
		"dynamic_uv snap, normal symmetric, summary kept", "node covariates only, symmetric", "tempered sampler, binary symmetric", "log-likelihood kept, symmetric")
	ord_induced = c("ordinal directed, rank 1", "ordinal bipartite, rank 1", "dynamic ab and uv, ordinal", "ordinal, a period with no observed cell",
		"one period only, ordinal bipartite, rank 2", "two-mode ordinal, first period with no observed cell")
	ord = c(ord_induced, "ordinal directed, explicit cutpoints")
	drho = c("dynamic_rho, normal directed", "dynamic_rho with dynamic_beta")
	nodraws = c("no draws of effects or positions kept", "dynamic, no draws kept")
	r = function(states, methods, pattern, reason) {
		g = expand.grid(state = states, method = methods, stringsAsFactors = FALSE)
		stt_refusal(g$state, g$method, rep(pattern, nrow(g)), rep(reason, nrow(g)))
	}
	rbind(
		r(all_st, "logLik", "A point log-likelihood is not stored", "logLik.lame never returns (help page): a sampler fit has no point likelihood"),
		r(all_st, "formula", "do not use a formula interface", "formula.lame never returns (help page)"),
		r(sym, c("ab_plot, both", "ab_plot, receiver", "ab_plot, receiver, snapshot"), "has no receiver \\(b\\) effects", "a symmetric fit has one effect per actor"),
		r(c("dynamic_beta all, rw2, poisson", "dynamic_beta all, matern32, four periods"), "detect_change_point",
			"works on coefficient paths of kind", "the reference supports ar1 and rw1 only (help page)"),
		r("dynamic_uv, uneven time_index", "detect_change_point", "requires equally spaced coefficient periods",
			"the reference needs equally spaced periods (help page)"),
		r(ord_induced, "forecast_pit, printed and plotted", "Ordinal PIT requires saved explicit posterior cutpoints",
			"data-induced cutpoints define no future threshold law (help page)"),
		r(c("poisson, every period but one with no observed cell", "binary, last period with no observed cell, moving effects and positions"),
			"forecast_pit, printed and plotted", "holds no observed dyad of the actors of the fit",
			"the period the cell holds out has no observed cell, so there is nothing to score (help page)"),
		r(ord, c("lfo, no refit, printed", "lfo, no refit, plotted", "lfo, refit"), "supports normal, binary and Poisson outcomes",
			"lfo scores normal, binary and Poisson outcomes (help page)"),
		r(drho, c("lfo, no refit, printed", "lfo, no refit, plotted", "lfo, refit"), "not available for `dynamic_rho = TRUE`",
			"no law for the reciprocity of a future period (help page)"),
		r(drho, "predict, h = 2, prediction interval", "Outcome forecasts are not implemented for period-specific reciprocity",
			"outcome forecasts are refused for dynamic_rho (help page)"),
		r(nodraws, c("simulate, seeded twice", "simulate, latent kept", "gof_temporal", "gof_temporal, reciprocity, printed"),
			"replicates the network from aligned saved\\s+draws", "joint replication needs the saved draws (simulate.lame help, class lame_simulate_draws)"),
		r(nodraws, "gof", "`?gof\\(\\)`? replicates networks from aligned saved draws", "joint replication needs the saved draws (gof help, class lame_predictive_draws)"),
		r("stopped by max_seconds before a draw", "glance", "has nothing to summarise", "no draws stored (lame help, max_seconds)"),
		r("gof off", c("gof_plot", "gof_plot, static type"), "fitted with `gof = FALSE`.*gof\\(fit\\)", "the fit stores no goodness of fit (gof_plot help, class lame_gof_plot_no_draws)"),
		r("two periods only", c("gof_temporal", "gof_temporal, reciprocity, printed"), "needs at least 3", "a trend needs three periods (gof_temporal help)"),
		r("two periods only", "lfo, refit", "would refit on one period", "moving terms need two training periods (lfo help, periods)"),
		r("one period only, ordinal bipartite, rank 2", c("gof_temporal", "gof_temporal, reciprocity, printed"), "needs at least 3", "a trend needs three periods (gof_temporal help)"),
		r("sender effects off, rank 1", c("ab_plot, sender", "ab_plot, both"), "no sender effects to plot", "a margin fitted with rvar = FALSE is zero (ab_plot help, class lame_ab_no_effect)"),
		r("one period only, ordinal bipartite, rank 2", c("lfo, no refit, printed", "lfo, no refit, plotted", "lfo, refit"), "this fit has one period", "lfo forecasts a period from the periods before it (lfo help, periods)"),
		r("no coefficients (no intercept, no covariates)", c("autoplot, beta", "trace_plot, beta"), "no regression coefficients",
			"nothing to draw: the fit has no coefficients (autoplot.lame help)"),
		r("log-likelihood kept, directed with dcor", c("loo", "waic"), "require observed-data likelihood factors",
			"directed cells do not factorise under an estimated dyadic correlation (loo help)"),
		r("log-likelihood kept, augmented scores", c("loo", "waic"), "require observed-data likelihood factors",
			"augmented latent scores are not observed-data likelihood factors (loo help)")
	)
}
