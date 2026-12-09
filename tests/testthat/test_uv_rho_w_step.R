# block draw of the persistence and the stationary variance of AR(1) coordinate paths

test_that('a fit draws the persistence and the stationary variance as a block', {
	skip_on_cran()
	set.seed(9)
	nA = 14L; nB = 12L; N = 4L
	Y = lapply(
		seq_len(N),
		function(t) { y = matrix(rpois(nA * nB, .6), nA, nB); y[1:4, ] = 0; dimnames(y) = list(
			sprintf('r%02d', 1:nA),
			sprintf('c%02d', 1:nB)
		); y }
	)
	fit = function(prior) suppressWarnings(suppressMessages(lame(
		Y,
		family = 'poisson',
		mode = 'bipartite',
		R_row = 1L,
		R_col = 1L,
		dynamic_uv = TRUE,
		burn = 30,
		nscan = 100,
		odens = 2,
		seed = 3,
		verbose = FALSE,
		gof = FALSE,
		plot = FALSE,
		prior = prior
	)))
	on = fit(list())
	expect_true(all(is.finite(on$rho_uv)) && all(is.finite(on$sigma_uv)))
	expect_true(all(on$sigma_uv^2 / (1 - on$rho_uv^2) <= 4 * (1 + 1e-9)))
})

test_that('a directed fit of the Student-t kind draws the persistence and the stationary variance as a block too', {
	skip_on_cran()
	set.seed(10)
	n = 16L; N = 4L
	Y = lapply(
		seq_len(N),
		function(t) { y = matrix(rpois(n * n, .5), n, n); diag(y) = NA; y[1:3, ] = 0; y[, 1:3] = 0; dimnames(y) = list(
			sprintf('a%02d', 1:n),
			sprintf('a%02d', 1:n)
		); y }
	)
	fit = function(prior) suppressWarnings(suppressMessages(lame(
		Y,
		family = 'poisson',
		R = 1L,
		dynamic_uv = TRUE,
		dynamic_uv_kind = 't',
		burn = 30,
		nscan = 100,
		odens = 2,
		seed = 3,
		verbose = FALSE,
		gof = FALSE,
		plot = FALSE,
		prior = c(list(als_start = FALSE), prior)
	)))
	on = fit(list())
	expect_true(all(is.finite(on$rho_uv)) && all(is.finite(on$sigma_uv)))
	expect_true(all(on$sigma_uv^2 / (1 - on$rho_uv^2) <= 4 * (1 + 1e-9)))
})
