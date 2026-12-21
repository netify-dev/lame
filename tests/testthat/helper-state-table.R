# the state-by-method table: every state a fit can be in is run through every method and exported
# function that takes the fit, and every call is held to invariants that need no reference answer
# (it runs, it is silent, its shape and names are those of the data, what two methods report agrees).
#
# rules of the table
# - a change that gives a fit a new state (a part that is dropped, withheld, attached or stored in
#   another form; a new kind of data the fit accepts) adds that state to the states of its route
# - a new method or exported function that takes a fit is added to the methods of its route
# - a cell that has no meaning is listed as a refusal with the message the user reads; an error that
#   is not listed fails the table
# - a defect found in one cell is closed only when every other cell of the same state passes
#
# a route (helper-state-table-<route>.R) provides three functions: its states, its methods and its
# refusals; test_state_table_<route>.R runs them

# a state: `build()` returns the fit; `in_state(fit)` is TRUE only when the fit is in the state the
# name claims (a builder that stops producing its state fails the table); `props` describe the fit to
# the methods (family, mode, rank and whatever the route's methods ask for); `conditions` are regular
# expressions of the warnings and messages the fitting call is known to give
stt_state = function(name, build, in_state = function(fit) TRUE, props = list(), conditions = character(0)) {
	stopifnot(is.character(name), length(name) == 1L, is.function(build), is.function(in_state), is.list(props))
	list(name = name, build = build, in_state = in_state, props = props, conditions = conditions)
}

# a method: `call(fit, st)` makes the call a user makes and returns its value (a plot is drawn inside
# the call, see stt_render); `applies(st)` says for which states the call exists at all (a method of
# another class, an argument the state does not have); `check(value, fit, st)` returns the invariants
# that do not hold, as strings (see stt_need); `conditions` are regular expressions of the messages
# and warnings the call is documented to give
stt_method = function(name, call, check = function(value, fit, st) character(0), applies = function(st) TRUE,
	conditions = character(0)) {
	stopifnot(is.character(name), length(name) == 1L, is.function(call), is.function(check), is.function(applies))
	list(name = name, call = call, check = check, applies = applies, conditions = conditions)
}

# the exact `$` of a fit or summary class (R/exact_dollar.R): a name that only starts a field gives NULL,
# the field itself its value; an object that could not be made (a summary a state refuses) has nothing to read
stt_exact_dollar = function(x) {
	if (is.null(x)) return(list(partial = NULL, whole = TRUE))
	nms = names(unclass(x)); short = substr(nms, 1L, nchar(nms) - 1L)
	k = which(nchar(nms) >= 3L & !short %in% nms)[1L]
	if (is.na(k)) return(list(partial = NULL, whole = TRUE))
	list(partial = do.call(`$`, list(x, short[k])), whole = identical(do.call(`$`, list(x, nms[k])), unclass(x)[[nms[k]]]))
}
stt_exact_dollar_check = function(v, fit, st) stt_need("a name that only starts a field gives NULL" = is.null(v$partial),
	"the field itself is returned" = isTRUE(v$whole))
stt_summary_or_null = function(fit) tryCatch(suppressWarnings(suppressMessages(summary(fit))), error = function(e) NULL)

# a refusal: the call stops with a message that matches `pattern` (a regular expression of the words
# the user reads); `reason` says why the cell has no meaning
# update() after the name of Y in the saved call has come to hold other data (?update.ame): a refusal of
# class lame_update_data_changed, or a refit on the stored values (fit$call_values) when the fit keeps them
stt_update_other_data = function(fit, ...) {
	f = fit
	f$call$Y = as.name(".stt_other_data")
	run = function() {
		.stt_other_data = matrix(1, 3, 3)
		tryCatch(update(f, ...), error = function(e) e)
	}
	run()
}
stt_update_other_data_ok = function(v, fit) {
	if (is.list(fit[["call_values"]]) || (isTRUE(fit[["freeze_call"]]) && !is.null(fit[["data_snapshot"]]))) return(inherits(v, "ame") && identical(dim(v$Y), dim(fit$Y)) && identical(dimnames(v$Y), dimnames(fit$Y)))
	inherits(v, "lame_update_data_changed")
}

# the fit of a state made again inside a function, from the arguments it carries (fit$call_values): its saved
# call names `vals`, which the caller does not hold (R49); the last one is kept, so the cells of a state share it
stt_in_function_env = new.env()
stt_fit_in_function = function(fit) {
	if (identical(stt_in_function_env$fit, fit)) return(stt_in_function_env$inner)
	vals = fit[["call_values", exact = TRUE]]
	if (!is.list(vals) || !length(vals)) stop("the fit carries no call_values")
	# a NULL seed: the call records the seed drawn for the fit
	if (is.numeric(fit$call[["seed"]])) vals["seed"] = list(fit$call[["seed"]])
	head = fit$call[[1L]]
	make = function(vals) eval(as.call(c(list(head), stats::setNames(lapply(names(vals), function(n) call("[[", quote(vals), n)), names(vals)))))
	inner = suppressMessages(suppressWarnings(make(vals)))
	stt_in_function_env$fit = fit; stt_in_function_env$inner = inner
	inner
}
# update() and lame_resume() of a fit made inside a function: never refused, and update() gives the fit's numbers
stt_in_function_update = function(fit, ...) {
	inner = stt_fit_in_function(fit)
	list(inner = inner, value = update(inner, ...))
}
stt_in_function_resume = function(fit, ...) {
	inner = stt_fit_in_function(fit)
	list(inner = inner, value = lame_resume(inner, ...))
}
stt_coef_numbers = function(f) if (!is.null(f[["BETA", exact = TRUE]]) && !inherits(f, "ame_als")) f$BETA else stats::coef(f)
# the refit inside a function has the fit's coefficients, and its update() its numbers (the numbers of the fit
# itself are those of a single run of its call, which a combined or interrupted fit is not; the grids of
# test_round8_fits.R compare them)
stt_in_function_same = function(v, fit) {
	stt_need("the refit inside a function has the fit's coefficients" = identical(colnames(as.matrix(stt_coef_numbers(v$inner))), colnames(as.matrix(stt_coef_numbers(fit)))) ||
			identical(names(stt_coef_numbers(v$inner)), names(stt_coef_numbers(fit))),
		# a fit stopped by max_seconds holds the draws of the time it had, which a rerun does not repeat: the same coefficients
		"update() has the numbers of the fit made inside a function (its coefficients, when stopped by max_seconds)" = if (isTRUE(v$inner[["terminated_early"]])) {
			identical(names(stt_coef_numbers(v$value)), names(stt_coef_numbers(v$inner))) && identical(colnames(as.matrix(stt_coef_numbers(v$value))), colnames(as.matrix(stt_coef_numbers(v$inner))))
		} else stt_gap(stt_coef_numbers(v$value), stt_coef_numbers(v$inner)) < 1e-8)
}

# plot(fit, which = w) for every panel w the method names, against the panel's own function (`own`, a named list of
# functions of the fit): both draw, or both refuse with the same class; a panel the fit lacks is refused with class
# lame_plot_panel (`lacks`, a named logical)
stt_plot_panels = function(fit, own, lacks = NULL) {
	out = character(0)
	cls = function(e) paste(setdiff(class(e), c("rlang_error", "error", "condition", "lame_error"))[1L])
	run = function(f) tryCatch({stt_render(f()); "drawn"}, error = cls)
	# plot() draws its panel itself: a call that only returns the panel is told apart
	run_plot = function(f) tryCatch(if (stt_pages(f) >= 1L) "drawn" else "nothing drawn by plot()", error = cls)
	for (w in names(own)) {
		a = run_plot(function() plot(fit, which = w))
		b = if (isTRUE(lacks[w])) "lame_plot_panel" else run(function() own[[w]](fit))
		if (!identical(a, b)) out[w] = sprintf("%s: plot gives %s, the panel's function %s", w, a, b)
	}
	out
}
# the additive-effects figures plot() draws: the two sides on one page, or the trajectories of each
# side on a page of its own when the effects move over the periods; one side when the fit has one
stt_effect_figures = function(f) {
	sym = isTRUE(f[["symmetric"]]) && !identical(f[["mode"]], "bipartite")
	sides = c(if (!identical(f[["rvar"]], FALSE)) "sender", if (!sym && !identical(f[["cvar"]], FALSE)) "receiver")
	if (is.null(f[["a_dynamic"]]) && is.null(f[["b_dynamic"]])) return(list(ab_plot(f, effect = if (length(sides) == 2L) "both" else sides)))
	lapply(sides, function(s) ab_plot(f, effect = s, plot_type = "trajectory"))
}
# plot() with an argument it does not take: refused with class lame_plot_argument, nothing handed to base graphics
stt_plot_other_argument = function(fit) tryCatch({plot(fit, cex = 2); "drawn"}, error = function(e) class(e))

stt_refusal = function(state, method, pattern, reason) {
	data.frame(state = state, method = method, pattern = pattern, reason = reason, stringsAsFactors = FALSE)
}

# the invariants that do not hold: each argument is named by the invariant and evaluates to TRUE when
# it holds; an invariant that cannot be evaluated does not hold
stt_need = function(...) {
	exprs = as.list(substitute(list(...)))[-1L]
	env = parent.frame()
	bad = character(0)
	for (i in seq_along(exprs)) {
		ok = tryCatch(eval(exprs[[i]], env), error = function(e) structure(FALSE, why = conditionMessage(e)))
		if (!isTRUE(ok)) {
			why = attr(ok, "why")
			bad = c(bad, paste0(names(exprs)[i], if (!is.null(why)) paste0(" (", why, ")")))
		}
	}
	bad
}

# draws a plot object (or each plot of a list) on a null device, so that a plot that cannot be drawn
# stops inside the call
# pages a call draws by itself, counted where grid and base graphics start a page; a plot method
# that only returns its ggplot draws none (needs an open device, as stt_call() gives)
stt_pages = function(fun) {
	n = 0L
	count = function(...) n <<- n + 1L
	hooks = c("before.grid.newpage", "before.plot.new")
	old = lapply(hooks, getHook)
	for (h in hooks) setHook(h, count, "append")
	on.exit(for (i in seq_along(hooks)) setHook(hooks[i], old[[i]], "replace"), add = TRUE)
	fun()
	n
}
stt_draws = function(v, fit, st) stt_need("plot() draws a page itself" = is.numeric(v) && v >= 1L)
# plot.lame() leaves a panel the fit cannot supply out with a message that says why (its help page), and
# says "No plots generated" when none of the panels asked for is left: a page, or that word
stt_pages_or_word = function(fun) {
	said = FALSE
	n = stt_pages(function() withCallingHandlers(fun(), message = function(m) if (grepl("No plots generated", conditionMessage(m))) said <<- TRUE))
	list(pages = n, said = said)
}
stt_draws_or_says = function(v, fit, st) stt_need(
	"plot() draws a page itself, or says that no panel is left" = v$pages >= 1L || v$said,
	"no page drawn and \"No plots generated\" said at once" = !(v$pages >= 1L && v$said))

stt_render = function(p) {
	if (inherits(p, c("ggplot", "patchwork", "gtable", "grob"))) {
		if (inherits(p, c("gtable", "grob")) && !inherits(p, "ggplot")) grid::grid.draw(p) else print(p)
	} else if (is.list(p) && !is.data.frame(p)) {
		for (q in p) if (inherits(q, c("ggplot", "patchwork", "gtable", "grob"))) stt_render(q)
	}
	invisible(p)
}

# largest absolute difference of the numbers two objects hold, in their order; names and dimensions
# are not compared (Inf when the counts or the places of the missing values differ)
stt_gap = function(a, b) {
	a = as.vector(unlist(a, use.names = FALSE)); b = as.vector(unlist(b, use.names = FALSE))
	if (length(a) != length(b)) return(Inf)
	if (!length(a)) return(0)
	if (!identical(is.na(a), is.na(b))) return(Inf)
	d = abs(a - b)
	d[is.na(d) & a == b] = 0
	if (all(is.na(d))) 0 else max(d, na.rm = TRUE)
}

# one call with everything it signals and prints
stt_call = function(fun) {
	w = character(0); m = character(0); err = NULL; val = NULL
	dev_before = grDevices::dev.cur()
	grDevices::pdf(NULL)
	dev_mine = grDevices::dev.cur()
	out = utils::capture.output(
		val <- withCallingHandlers(
			tryCatch(fun(), error = function(e) { err <<- conditionMessage(e); NULL }),
			warning = function(c) { w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning") },
			message = function(c) { m <<- c(m, conditionMessage(c)); invokeRestart("muffleMessage") }
		)
	)
	if (dev_mine %in% grDevices::dev.list()) grDevices::dev.off(dev_mine)
	if (dev_before > 1L && dev_before %in% grDevices::dev.list()) grDevices::dev.set(dev_before)
	list(value = val, error = err, warnings = w, messages = m, output = out)
}

# signalled conditions that none of the patterns allows
stt_unlisted = function(x, patterns) {
	x = gsub("\\s+", " ", x)
	if (!length(patterns)) return(x)
	x[!vapply(x, function(s) any(vapply(patterns, function(p) grepl(p, s), logical(1))), logical(1))]
}

# the table of one route: one row per state and method that applies, with the outcome
#   ok          the call ran silently and every invariant holds
#   refused     the call stopped with the listed message
#   NOT BUILT   the fitting call of the state stopped
#   CONDITION   the fitting call, or the method, gave a warning or message that is not listed
#   NOT IN STATE the fit is not in the state the name claims
#   ERROR       the method stopped and no refusal is listed
#   INVARIANT   the call ran and an invariant does not hold
#   REFUSAL     a refusal is listed and the call ran, or stopped with other words
#   CHANGED     the fit is not identical after the calls
# `only_states` and `only_methods` restrict the run by name
stt_run = function(states, methods, refusals = NULL, only_states = NULL, only_methods = NULL) {
	if (is.null(refusals)) refusals = stt_refusal(character(0), character(0), character(0), character(0))
	stopifnot(!anyDuplicated(vapply(states, `[[`, "", "name")), !anyDuplicated(vapply(methods, `[[`, "", "name")))
	rows = list()
	add = function(state, method, outcome, detail = "") {
		rows[[length(rows) + 1L]] <<- data.frame(state = state, method = method, outcome = outcome,
			detail = substr(paste(detail, collapse = "; "), 1L, 500L), stringsAsFactors = FALSE)
	}
	for (st in states) {
		if (!is.null(only_states) && !st$name %in% only_states) next
		b = stt_call(st$build)
		if (!is.null(b$error)) { add(st$name, "(fit)", "NOT BUILT", b$error); next }
		fit = b$value
		extra = stt_unlisted(c(b$warnings, b$messages), st$conditions)
		if (length(extra)) add(st$name, "(fit)", "CONDITION", extra)
		inside = tryCatch(isTRUE(st$in_state(fit)), error = function(e) FALSE)
		if (!inside) { add(st$name, "(fit)", "NOT IN STATE"); next }
		if (!length(extra)) add(st$name, "(fit)", "ok")
		# the record of a fit of ame(), lame() or the fast route is well formed in every state (R/fit_record.R)
		if (inherits(fit, "ame") || inherits(fit, "ame_als")) {
			rec_bad = tryCatch(lame:::.lame_record_check(fit), error = function(e) paste("the check stopped:", conditionMessage(e)))
			if (length(rec_bad)) add(st$name, "(record)", "INVARIANT", rec_bad) else add(st$name, "(record)", "ok")
		}
		before = fit
		st$fit = fit
		for (m in methods) {
			if (!is.null(only_methods) && !m$name %in% only_methods) next
			if (!isTRUE(tryCatch(m$applies(st), error = function(e) FALSE))) next
			r = stt_call(function() m$call(fit, st))
			ref = refusals[refusals$state == st$name & refusals$method == m$name, , drop = FALSE]
			if (nrow(ref)) {
				if (is.null(r$error)) add(st$name, m$name, "REFUSAL", "a refusal is listed and the call ran")
				else if (!any(vapply(ref$pattern, grepl, logical(1), x = gsub("\\s+", " ", r$error)))) add(st$name, m$name, "REFUSAL", r$error)
				else add(st$name, m$name, "refused")
				next
			}
			if (!is.null(r$error)) { add(st$name, m$name, "ERROR", r$error); next }
			extra = stt_unlisted(c(r$warnings, r$messages), m$conditions)
			if (length(extra)) { add(st$name, m$name, "CONDITION", extra); next }
			bad = tryCatch(m$check(r$value, fit, st), error = function(e) paste("the check stopped:", conditionMessage(e)))
			if (length(bad)) add(st$name, m$name, "INVARIANT", bad) else add(st$name, m$name, "ok")
		}
		if (!identical(fit, before)) add(st$name, "(fit)", "CHANGED", "the fit differs after the calls")
	}
	if (!length(rows)) return(data.frame(state = character(0), method = character(0), outcome = character(0),
		detail = character(0), stringsAsFactors = FALSE))
	do.call(rbind, rows)
}

# the cells of a table that fail, one string each
stt_failures = function(tab) {
	bad = tab[!tab$outcome %in% c("ok", "refused"), , drop = FALSE]
	sprintf("%s | %s | %s: %s", bad$state, bad$method, bad$outcome, bad$detail)
}

# coef() of a sampler fit equals the estimates of summary(), a withheld one NA in both
stt_coef_is_summary = function(v, fit) {
	tab = summary(fit)$coefficients
	if (is.null(tab) || !all(names(v) %in% rownames(tab))) return(FALSE)
	est = as.matrix(tab)[names(v), 1]
	identical(unname(is.na(est)), unname(is.na(v))) && max(c(0, abs(est - v)), na.rm = TRUE) <= 1e-10 * (1 + max(c(0, abs(v)), na.rm = TRUE))
}
