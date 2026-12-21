# scale split and gauge of the factors, unless prior$uv_split_move is FALSE
skip_on_cran()

usp_panel = function(n = 24L, Tn = 2L, seed = 3L) {
	set.seed(seed)
	rn = sprintf('a%02d', seq_len(n))
	U = matrix(rnorm(n * 2, 0, .8), n); V = matrix(rnorm(n * 2, 0, .8), n)
	Y = lapply(
		seq_len(Tn),
		function(t) { y = U %*% t(V) + matrix(rnorm(n * n), n); diag(y) = NA; dimnames(y) = list(rn, rn); y }
	)
	names(Y) = paste0('p', seq_len(Tn))
	Y
}
# the counts cover the block the fit holds, so the chain is decided on its first block
usp_fit = function(Y, ..., prior = list(), burn = 20, nscan = 60) suppressWarnings(suppressMessages(lame(
	Y,
	family = 'normal',
	R = 2L,
	burn = burn,
	nscan = nscan,
	odens = 1,
	seed = 5,
	verbose = FALSE,
	gof = FALSE,
	plot = FALSE,
	prior = utils::modifyList(list(chain_extensions = 0), prior),
	posterior_opts = list(save_UV = TRUE),
	...
)))

test_that('lame() and ame() draw the split by default, record it, and the switch omits it', {
	Y = usp_panel()
	on = usp_fit(Y)
	off = usp_fit(Y, prior = list(uv_split_move = FALSE))
	expect_equal(unname(on$uv_split_move['visits']), 80)
	expect_gt(unname(on$uv_split_move['moved']), 70)
	expect_null(off$uv_split_move)
	expect_false(identical(on$BETA, off$BETA))
	expect_error(usp_fit(Y, prior = list(uv_split_move = 'no')), 'uv_split_move')
	a = suppressWarnings(
		suppressMessages(
			ame(
				Y[[1]],
				family = 'normal',
				R = 2L,
				burn = 20,
				nscan = 60,
				odens = 1,
				seed = 5,
				verbose = FALSE,
				gof = FALSE,
				plot = FALSE
			)
		)
	)
	expect_equal(unname(a$uv_split_move['visits']), 80)
	a0 = suppressWarnings(
		suppressMessages(
			ame(
				Y[[1]],
				family = 'normal',
				R = 2L,
				burn = 20,
				nscan = 60,
				odens = 1,
				seed = 5,
				verbose = FALSE,
				gof = FALSE,
				plot = FALSE,
				prior = list(uv_split_move = FALSE)
			)
		)
	)
	expect_null(a0$uv_split_move)
	expect_error(
		suppressWarnings(
			ame(
				Y[[1]],
				family = 'normal',
				R = 2L,
				burn = 5,
				nscan = 10,
				odens = 1,
				verbose = FALSE,
				gof = FALSE,
				plot = FALSE,
				prior = list(uv_split_move = 'no')
			)
		),
		'uv_split_move'
	)
	# moving positions draw the split of their paths; hold off the drift check so the record is not extended
	local_mocked_bindings(
		.lame_chain_moving = function(fit, ...) data.frame(parameter = character(0), text = character(0)),
		.package = 'lame'
	)
	d = usp_fit(Y, dynamic_uv = TRUE)
	expect_equal(unname(d$uv_split_move['visits']), 80)
})

test_that('the split of the scale mixes at nominal speed with the move', {
	skip_on_cran()
	Y = usp_panel(30L, 2L, 4L)
	ess = function(x) { x = x - mean(x); a = acf(
		x,
		lag.max = 300,
		plot = FALSE
	)$acf[-1]; k = which(a < .05)[1]; if (is.na(k)) k = 300; length(x) / (1 + 2 * sum(a[seq_len(k - 1L)])) }
	split = function(f) vapply(
		seq_len(dim(f$U_samples)[3]),
		function(s) log(sqrt(sum(f$U_samples[, , s]^2)) / sqrt(sum(f$V_samples[, , s]^2))),
		0
	)
	on = split(usp_fit(Y, burn = 200, nscan = 2000))
	off = split(usp_fit(Y, prior = list(uv_split_move = FALSE), burn = 200, nscan = 2000))
	expect_gt(ess(on), 3 * ess(off))
	expect_gt(ess(on), 500)
	se = sqrt(var(on) / ess(on) + var(off) / ess(off))
	expect_lt(abs(mean(on) - mean(off)) / se, 4.5)
})

test_that('a dynamic_rho fit with moving actor effects and static positions draws the whole gauge and settles', {
	skip_on_cran()
	# the sweep cell uni_normal_ab_drho_none_int at a small size: directed normal panel, a dyadic correlation path
	set.seed(8121)
	n = 16L; N = 4L; rn = sprintf('a%02d', seq_len(n))
	U = matrix(rnorm(n * 2, 0, .8), n); V = matrix(rnorm(n * 2, 0, .8), n)
	Y = lapply(seq_len(N), function(t) {
		rt = c(.2, .4, .5, .3)[t]
		z1 = matrix(rnorm(n * n), n); z2 = matrix(rnorm(n * n), n)
		e = z1; lo = lower.tri(e); e[lo] = rt * t(z1)[lo] + sqrt(1 - rt^2) * z2[lo]
		y = -.5 + rnorm(n, 0, .3) + U %*% t(V) + .5 * e
		diag(y) = NA; dimnames(y) = list(rn, rn); y
	})
	names(Y) = paste0('t', seq_len(N))
	run = function(...) suppressWarnings(suppressMessages(lame(
		Y,
		family = 'normal',
		R = 2L,
		dynamic_ab = TRUE,
		dynamic_rho = TRUE,
		odens = 10,
		seed = 7,
		cores = 1,
		verbose = FALSE,
		gof = FALSE,
		plot = FALSE,
		...
	)))
	# the gauge of the static positions has its own step and the split settles
	fit = run(burn = 300, nscan = 1200, chains = 2)
	expect_s3_class(fit, 'lame')
	rh = fit$rhat
	expect_true('uv_split' %in% rh$parameter)
	expect_lt(rh$rhat[rh$parameter == 'uv_split'], 1.05)
})

test_that('with the switch off the gauge and the symmetric split are never drawn', {
	Y = usp_panel(12L, 2L, 5L)
	expect_null(usp_fit(Y, prior = list(uv_split_move = FALSE), burn = 5, nscan = 10)$uv_split_move)
	Ys = lapply(Y, function(y) { y = (y + t(y)) / 2; y })
	expect_null(usp_fit(Ys, symmetric = TRUE, prior = list(uv_split_move = FALSE), burn = 5, nscan = 10)$uv_split_move)
	expect_s3_class(
		suppressWarnings(suppressMessages(ame(
			Ys[[1]],
			family = 'normal',
			R = 2L,
			symmetric = TRUE,
			burn = 5,
			nscan = 10,
			odens = 1,
			verbose = FALSE,
			gof = FALSE,
			plot = FALSE,
			prior = list(uv_split_move = FALSE)
		))),
		'ame'
	)
})

test_that('symmetric lame() and ame() draw the split of their columns by default', {
	Ys = lapply(usp_panel(12L, 2L, 6L), function(y) { y = (y + t(y)) / 2; y })
	f = usp_fit(Ys, symmetric = TRUE, burn = 10, nscan = 20)
	expect_equal(unname(f$uv_split_move['visits']), 30)
	expect_gt(unname(f$uv_split_move['moved']), 20)
	a = suppressWarnings(suppressMessages(ame(
		Ys[[1]],
		family = 'normal',
		R = 2L,
		symmetric = TRUE,
		burn = 10,
		nscan = 20,
		odens = 1,
		verbose = FALSE,
		gof = FALSE,
		plot = FALSE
	)))
	expect_equal(unname(a$uv_split_move['visits']), 30)
})
