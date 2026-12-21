# static low-rank block of the penalised dynamic fit under a ridge on its factors
# the ridge keeps the binary and sparse count objectives bounded below (quasi-separation)

# penalised weighted low-rank objective of the product U V'
.lda_lowrank_obj_ridge <- function(U, V, Rbar, C, obs_dyad, ridge) {
	.ae_lowrank_obj(tcrossprod(U, V), Rbar, C, obs_dyad) + ridge * (sum(U^2) + sum(V^2))
}

# weighted alternating ridge regressions (directed), rebalancing the factors after each sweep
.lda_lowrank_als_ridge <- function(
	Rbar,
	C,
	obs_dyad,
	R,
	U_init,
	V_init,
	ridge,
	maxit = 25L,
	tol = 1e-6
) {
	# the regressions of the static route with the ridge (R/ame_als_lowrank.R)
	.ae_lowrank_als(Rbar, C, obs_dyad, U_init, V_init, maxit = maxit, tol = tol, ridge = ridge, R = R)
}

# ridge version of .ae_lowrank_update(): "mm" and the eigenmodel soft-threshold,
# "als" runs the ridge regressions from one such step, "hybrid" keeps the better
.lda_lowrank_update_ridge <- function(Omat, Rbar, C, obs_dyad, R, symmetric, method, ridge) {
	if (method == "mm" || symmetric) {
		return(.ae_lowrank_mm(Omat, Rbar, C, obs_dyad, R, symmetric, ridge = ridge))
	}
	seed <- .ae_lowrank_mm(Omat, Rbar, C, obs_dyad, R, symmetric, maxit = 1L, ridge = ridge)
	als <- .lda_lowrank_als_ridge(Rbar, C, obs_dyad, R, seed$U, seed[["V"]], ridge)
	if (method == "als") return(als)
	mm <- .ae_lowrank_mm(Omat, Rbar, C, obs_dyad, R, symmetric, ridge = ridge)
	if (als$obj <= .lda_lowrank_obj_ridge(mm$U, mm[["V"]], Rbar, C, obs_dyad, ridge)) als else mm
}
