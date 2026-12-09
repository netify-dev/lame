skip_on_cran()

.binary_repair_panel = function() {
	withr::local_seed(71440)
	actors = paste0('n', c(7, 2, 5, 1, 4, 6, 3))
	lapply(seq_len(3), function(t) {
		z = matrix(rnorm(49), 7, dimnames = list(actors, actors))
		diag(z) = NA_real_
		z
	})
}

test_that('disabled dynamic actor margins remain exactly zero', {
	y = .binary_repair_panel()
	for (family in c('binary', 'normal')) for (margin in c('row', 'col')) {
		f = lame(
			if (family == 'binary') lapply(y, function(z) 1 * (z > 0)) else y,
			family = family,
			R = 0,
			dynamic_ab = TRUE,
			rvar = margin == 'row',
			cvar = margin == 'col',
			seed = 7886,
			burn = 20,
			nscan = 40,
			odens = 10,
			gof = FALSE,
			verbose = FALSE
		)
		sv = f$start_vals$checkpoint_state$values
		fields = if (margin == 'row') c('b', 'b_lev', 'b_mat') else c('a', 'a_lev', 'a_mat')
		expect_true(all(vapply(fields, function(k) all(sv[[k]] == 0), TRUE)))
		expect_true(all(unlist(f$tryErrorChecks) == 0))
	}
})

test_that('symmetric binary fits use the exact block with static and dynamic actors', {
	y = lapply(.binary_repair_panel(), function(z) 1 * (z + t(z) > 0))
	for (dynamic in c(FALSE, TRUE)) {
		f = lame(
			y,
			family = 'binary',
			symmetric = TRUE,
			dynamic_ab = dynamic,
			R = 1,
			seed = 7886,
			burn = 30,
			nscan = 100,
			odens = 10,
			gof = FALSE,
			verbose = FALSE
		)
		expect_true(all(is.finite(f$BETA)))
		expect_true(all(unlist(f$tryErrorChecks) == 0))
	}
	a = ame(
		y[[1]],
		family = 'binary',
		symmetric = TRUE,
		R = 1,
		seed = 7886,
		burn = 30,
		nscan = 100,
		odens = 10,
		gof = FALSE,
		verbose = FALSE
	)
	expect_true(all(is.finite(a$BETA)))
	expect_true(all(unlist(a$tryErrorChecks) == 0))
})
