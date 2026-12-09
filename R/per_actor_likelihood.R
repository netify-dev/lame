# per-period offset of the actor-specific slopes: each slope times its row (or column) covariate
.lame_per_actor_offset <- function(theta, covariates, kind) {
	out <- array(0, c(dim(covariates[[1L]]), length(covariates)))
	for (t in seq_along(covariates)) {
		out[, , t] <- sweep(
			covariates[[t]],
			if (identical(kind, "row")) 1L else 2L,
			theta[, t],
			`*`
		)
	}
	out
}
