# the first argument of every exported function, given each kind of object the package makes and a set of
# plain R values: the call answers, or refuses with a classed error (class lame_error). An R error is a defect.

test_that("every exported function answers or refuses its first argument by class", {
	skip_on_cran()
	qq = function(e) suppressWarnings(suppressMessages(e))
	n = 10; nm = paste0("a", 1:n)
	mk = function(s) { set.seed(s); Y = matrix(rnorm(n * n), n, n, dimnames = list(nm, nm)); diag(Y) = NA; Y }
	Yl = lapply(c(t1 = 1, t2 = 2, t3 = 3, t4 = 4), mk)
	Xl = lapply(c(t1 = 11, t2 = 12, t3 = 13, t4 = 14), function(s) {
		set.seed(s); array(rnorm(n * n), c(n, n, 1), dimnames = list(nm, nm, "x1"))
	})
	o = list()
	o$ame = qq(ame(Yl[[1]], Xdyad = Xl[[1]], R = 1, nscan = 60, burn = 20, odens = 1, chains = 1, verbose = FALSE, plot = FALSE))
	o$lame = qq(lame(Yl, Xdyad = Xl, R = 1, nscan = 60, burn = 20, odens = 1, chains = 1, verbose = FALSE, plot = FALSE))
	o$als = qq(ame_als(Yl[[1]], Xdyad = Xl[[1]], R = 1, verbose = FALSE))
	o$lals = qq(lame(Yl, Xdyad = Xl, R = 1, method = "als", verbose = FALSE))
	o$multi = qq(lame_multi(list(p1 = Yl, p2 = lapply(Yl, function(y) y + 1)), Xdyad_list = list(p1 = Xl, p2 = Xl),
		R = 0, nscan = 60, burn = 20, odens = 1, chains = 1, verbose = FALSE, plot = FALSE))
	o$boot = qq(ame_als_bootstrap(o$als, R = 40, seed = 1, verbose = FALSE))
	o$sum_ame = summary(o$ame); o$sum_als = summary(o$als); o$sum_multi = summary(o$multi)
	o$gof = qq(gof(o$ame, nsim = 10, verbose = FALSE))
	# the gof() table is a plain matrix, which the shared generics hand on like any other
	made = setdiff(names(o), "gof")
	o = c(o, list(null = NULL, na = NA, one = 1, neg = -1, txt = "a", flag = TRUE, empty = list(), lst = list(1, 2),
		df = data.frame(a = 1:3, b = c("x", "y", "z")), fn = mean, fac = factor(c("a", "b")), frm = y ~ x,
		env = new.env(), chr0 = character(0), cplx = 1i, dte = Sys.Date(), zero = 0, frac = 1.5, two = c(1, 2), inf = Inf,
		nan = NaN, num0 = numeric(0), mat = matrix(1, 2, 2), nachr = NA_character_))
	# further required arguments, so that the first one is reached
	more = list(
		list_to_array = list(Y = Yl, Xdyad = NULL, Xrow = NULL, Xcol = NULL),
		evaluate_heldout = list(y_pred = Yl[[1]], mask = !is.na(Yl[[1]])),
		forecast_pit = list(y_future = Yl[[1]]),
		latent_similarity = list(nodes = c("a1", "a2")),
		snap_category_summary = list(groups = list(g = c("a1", "a2")))
	)
	# generics shared with other packages hand an object that is not lame's to that package; autoplot is ggplot2's own
	shared = c("tidy", "glance", "as_draws", "loo", "waic", "autoplot")
	ns = asNamespace("lame")
	fns = sort(getNamespaceExports("lame"))
	fns = fns[vapply(fns, function(f) is.function(get(f, ns)), logical(1))]
	expect_gt(length(fns), 40)
	pdf(NULL); on.exit(dev.off(), add = TRUE)
	raw = character(0)
	for (f in fns) for (k in names(o)) {
		if (f %in% shared && (!(k %in% made) || f == "autoplot")) next
		msg = tryCatch({
			utils::capture.output(qq(do.call(get(f, ns), c(list(o[[k]]), more[[f]]))))
			NULL
		}, error = function(e) {
			if (inherits(e, "lame_error")) return(NULL)
			m = conditionMessage(e)
			if (grepl("is missing, with no default", m, fixed = TRUE)) return(NULL)
			substr(gsub("\\s+", " ", m), 1, 90)
		})
		if (!is.null(msg)) raw = c(raw, paste0(f, "(<", k, ">): ", msg))
	}
	expect_identical(raw, character(0))
})
