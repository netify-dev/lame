# uv_plot draws each actor of a symmetric fit once

sym_net = function(n = 10, seed = 1) {
	set.seed(seed)
	nm = sprintf("a%02d", 1:n)
	y = matrix(rnorm(n * n), n, n, dimnames = list(nm, nm))
	y[lower.tri(y)] = t(y)[lower.tri(y)]
	diag(y) = NA
	y
}

sym_mcmc = list(nscan = 100, burn = 10, odens = 1, verbose = FALSE, chains = 1, gof = FALSE)

# every text string in a grob tree
grob_text = function(x) {
	out = character(0)
	if (is.character(x$label)) out = x$label
	kids = c(if (inherits(x, "gTree")) x$children, if (inherits(x, "gtable")) x$grobs)
	c(out, unlist(lapply(kids, grob_text)))
}

# no side wording and no node-type legend anywhere in the drawn plot
expect_one_side = function(p) {
	g = ggplot2::ggplotGrob(p)
	expect_false(any(grepl("Sender|Receiver|Node type", c(unlist(p$labels), grob_text(g)))))
	boxes = g$grobs[grepl("^guide-box", g$layout$name)]
	legend_txt = unlist(lapply(boxes, grob_text))
	expect_false(any(legend_txt %in% c("Actor", "type")))
	if (!is.null(p$data$type)) expect_equal(unique(as.character(p$data$type)), "Actor")
}

test_that("a symmetric ame() fit at rank 2 draws each actor once", {
	y = sym_net()
	fit = do.call(ame, c(list(y, R = 2, symmetric = TRUE), sym_mcmc))
	for (lay in c("circle", "biplot")) {
		expect_no_warning(p <- suppressMessages(uv_plot(fit, layout = lay)))
		expect_equal(nrow(p$data), 10L)
		expect_equal(sort(p$data$name), rownames(y))
		expect_one_side(p)
	}
	# one dotted circle in the circle layout
	p = suppressMessages(uv_plot(fit))
	expect_equal(length(unique(ggplot2::layer_data(p, 1)$group)), 1L)
	# colors take one value per actor
	cl = rep(c("red", "blue"), 5)
	expect_no_warning(p <- suppressMessages(uv_plot(fit, colors = cl)))
	expect_equal(p$data$color, cl)
	expect_one_side(p)
	# each tie is drawn once, between two drawn nodes
	yb = !is.na(y) & y > 0.5
	expect_no_warning(p <- suppressMessages(uv_plot(fit, Y = yb, show.edges = TRUE)))
	seg = ggplot2::layer_data(p, 2)
	expect_equal(nrow(seg), sum(yb[upper.tri(yb)]))
	ends = paste(round(c(seg$xend, seg$x), 10), round(c(seg$yend, seg$y), 10))
	expect_true(all(ends %in% paste(round(p$data$x, 10), round(p$data$y, 10))))
	expect_error(uv_plot(fit, nodes = "row"), "one set of positions")
})

test_that("a symmetric ame() fit at rank 3 draws each actor once in every panel", {
	y = sym_net(seed = 2)
	fit = do.call(ame, c(list(y, R = 3, symmetric = TRUE), sym_mcmc))
	expect_no_warning(p <- suppressMessages(uv_plot(fit)))
	expect_equal(nrow(p$data), 10L)
	expect_one_side(p)
	for (lay in c("circle", "biplot")) {
		expect_no_warning(p <- suppressMessages(uv_plot(fit, dims = 1:3, layout = lay)))
		expect_equal(as.vector(table(p$data$panel)), rep(10L, 3))
		expect_one_side(p)
	}
	cl = rep(c("red", "blue"), 5)
	expect_no_warning(p <- suppressMessages(uv_plot(fit, dims = 1:3, colors = cl)))
	expect_equal(p$data$color, rep(cl, 3))
	expect_one_side(p)
})

test_that("symmetric lame() fits draw each actor once per period", {
	yl = setNames(lapply(1:3, function(t) sym_net(seed = 10 + t)), paste0("t", 1:3))
	fit = do.call(lame, c(list(yl, R = 2, symmetric = TRUE), sym_mcmc))
	expect_no_warning(p <- suppressMessages(uv_plot(fit)))
	expect_equal(nrow(p$data), 10L)
	expect_one_side(p)
	fd = do.call(lame, c(list(yl, R = 2, symmetric = TRUE, dynamic_uv = TRUE), sym_mcmc))
	expect_no_warning(p <- suppressMessages(uv_plot(fd)))
	expect_equal(nrow(p$data), 10L)
	expect_one_side(p)
	expect_no_warning(p <- suppressMessages(uv_plot(fd, plot_type = "trajectory")))
	expect_equal(nrow(p$data), 30L)
	expect_one_side(p)
	expect_no_warning(p <- suppressMessages(uv_plot(fd, plot_type = "faceted")))
	expect_equal(as.vector(table(p$data$time)), rep(10L, 3))
	expect_one_side(p)
})
