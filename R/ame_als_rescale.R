# a normal response whose spread is outside the range the compiled updates are conditioned for
# (.ae_normal_sd_range) is fitted in units of its standard deviation s and the fit is returned in the
# response's units: every quantity takes the power of s of its unit (the normal priors are set from
# the data, so the model is equivariant), and the log densities and log determinants their shift

# standard deviations of the observed response fitted without rescaling
.ae_normal_sd_range <- c(1e-6, 1e8)

# whether a normal response of standard deviation `ysd` is fitted in its own units
.ae_normal_in_range <- function(ysd) {
	!is.finite(ysd) || (ysd >= .ae_normal_sd_range[1L] && ysd <= .ae_normal_sd_range[2L])
}

# the response and the prior in units of s
.ae_rescale_response <- function(Y, s) {
	if (is.list(Y) && !is.data.frame(Y)) return(lapply(Y, function(y) y / s))
	Y / s
}
.ae_rescale_prior <- function(prior, s) {
	if (!is.null(prior$s20)) prior$s20 <- prior$s20 / s^2
	prior
}

# power of s of the factor matrices: U and V of a directed unipartite fit carry half the unit each,
# a bipartite fit reports the factors of the mode with fewer actors at scale 1 and the other mode's carry
# the unit (in the fit's canonical orientation the columns are held, R/ame_als_orientation.R), and an
# undirected fit has orthonormal U = V with the unit in L (its factor F carries half)
.ae_factor_powers <- function(fit) {
	if (isTRUE(fit$symmetric)) return(c(U = 0, V = 0, F = 0.5))
	if (identical(fit$mode, "bipartite")) {
		return(if (isTRUE(fit$orientation$transposed)) c(U = 0, V = 1, F = 0) else c(U = 1, V = 0, F = 0))
	}
	c(U = 0.5, V = 0.5, F = 0)
}

# the fit of y / s, returned in the units of y
.ae_unscale_normal <- function(fit, s) {
	ls <- log(s)
	fp <- .ae_factor_powers(fit)
	eu <- fp[["U"]]; ev <- fp[["V"]]
	sym <- isTRUE(fit$symmetric)
	n_cells <- sum(is.finite(unlist(fit$Y, use.names = FALSE)))
	n_dens <- if (sym) n_cells / 2 else n_cells
	n_a <- length(fit$a); n_b <- length(fit$b)
	n_vb <- if (sym) n_a else n_a + n_b
	R <- if (is.null(fit$U)) 0L else ncol(as.matrix(fit$U))
	nr <- length(fit$row_names); nc <- length(fit$col_names)
	# the Laplace term of a two-mode fit counts the factors of the mode with more actors, the mode that carries the unit
	k_factors <- if (R == 0L) 0 else if (sym) 2 * nr * R * fp[["F"]] * 2 else if (identical(fit$mode, "bipartite")) 2 * R * max(nr, nc) else 2 * R * (nr * eu + nc * ev)
	k_effects <- 2 * (n_a + n_b)
	# power of s of the variance components and of their vectors, by name
	vc_pow <- function(x) {
		nm <- if (is.matrix(x)) rownames(x) else names(x)
		if (is.null(nm)) return(2)
		ifelse(nm == "rho", 0, 2)
	}
	# shift of the log scale quantities (per log s)
	shift <- c(
		objective = 2 * n_cells, deviance_laplace = 2 * n_cells, value = 2 * n_cells,
		log_marginal = -n_dens, elbo = -n_dens, ell = -n_dens, mode_log_marginal = -n_dens, elbo_lower = -n_dens,
		vb_objective = -(n_dens - n_vb - 1), effects = k_effects, factors = k_factors,
		logdet_effects = -k_effects, logdet_joint = -(k_effects + k_factors)
	)
	powers <- list(
		# response units
		"^\\$(mu|beta|a|b|APM|BPM|coefficients|L|UVPM|ULUPM|a_sd|b_sd|UVPM_sd|ULUPM_sd|L_sd|L_ci|multistart_coefficients)$" = 1,
		"^\\$multistart_alternative\\$coefficients$" = 1,
		"^\\$(EZ|fitted|YPM|residuals|working_residuals|Y)(\\$|$)" = 1,
		"^\\$eb\\$(mu_int|a_raw|b_raw|gamma|se|suv)$" = 1,
		"^\\$eb\\$population\\$intercept$" = 1,
		"^\\$eb\\$report_fold\\$(state|report)\\$(mu|coefficients|a|b|APM|BPM|UVPM|L|ULUPM)$" = 1,
		"^\\$eb\\$report_fold\\$(const|a_row|b_col)$" = 1,
		"^\\$eb\\$factor_posterior\\$prior\\$(suv0|psi|Suv|tau)$" = 1,
		"^\\$eb\\$factor_posterior\\$prior\\$Lam$" = -1,
		"^\\$eb\\$retirement\\$steps\\$[0-9]+\\$(strength|strengths)$" = 1,
		# factors
		"^\\$(U|U_sd)$" = eu, "^\\$(V|V_sd)$" = ev,
		"^\\$eb\\$report_fold\\$(state|report)\\$U$" = eu, "^\\$eb\\$report_fold\\$(state|report)\\$V$" = ev,
		"^\\$eb\\$factor_posterior\\$F$" = fp[["F"]],
		"^\\$eb\\$(sig2_u)$" = 2 * (if (sym) fp[["F"]] else eu), "^\\$eb\\$(sig2_v)$" = 2 * (if (sym) fp[["F"]] else ev),
		"^\\$eb\\$variational\\$scale\\$s$" = 2 * (if (sym) fp[["F"]] else eu),
		"^\\$eb\\$factor_posterior\\$(Sig|Sig_mf)$" = 2 * (if (sym) fp[["F"]] else eu),
		"^\\$eb\\$factor_posterior\\$(Om|Om_mf)$" = 2 * ev,
		"^\\$eb\\$factor_posterior\\$prior\\$su$" = 2 * eu, "^\\$eb\\$factor_posterior\\$prior\\$sv$" = 2 * ev,
		# squared units
		"^\\$(s2|ve_working|vc_raw|deviance)$" = 2,
		"^\\$eb\\$(sab|Sab0|vcov|vcov_cond|ve)$" = 2,
		"^\\$eb\\$population\\$vcov$" = 2,
		"^\\$vc_noise$" = 4, "^\\$eb\\$vc_information$" = -4,
		"^\\$obs_weights$" = -2, "^\\$eb\\$pair\\$cross$" = -2
	)
	shifts <- list(
		"^\\$(objective|multistart_sse|multistart_deviance)$" = "objective",
		"^\\$eb\\$laplace\\$(value|deviance)$" = "value",
		"^\\$eb\\$(log_marginal|laplace\\$log_marginal|variational\\$mode_log_marginal)$" = "log_marginal",
		"^\\$eb\\$variational\\$(elbo|ell)$" = "elbo",
		"^\\$eb\\$variational\\$objective$" = "vb_objective",
		"^\\$eb\\$laplace\\$effects$" = "effects", "^\\$eb\\$laplace\\$factors$" = "factors",
		"^\\$eb\\$laplace\\$logdet_effects$" = "logdet_effects", "^\\$eb\\$laplace\\$logdet_joint$" = "logdet_joint",
		"^\\$eb\\$(retirement\\$steps\\$[0-9]+\\$|unsettled\\$)(elbo|elbo_lower)$" = "elbo"
	)
	match_first <- function(p, tab) {
		for (re in names(tab)) if (grepl(re, p)) return(tab[[re]])
		NULL
	}
	walk <- function(x, p) {
		if (is.environment(x) || is.function(x) || is.null(x)) return(x)
		if (is.list(x) && !is.data.frame(x)) {
			nm <- names(x)
			for (k in seq_along(x)) {
				key <- if (is.null(nm) || nm[k] == "") k else nm[k]
				if (!is.null(x[[k]])) x[[k]] <- walk(x[[k]], paste0(p, "$", key))
			}
			return(x)
		}
		if (!is.numeric(x) || is.integer(x)) return(x)
		# variance components and their intervals, by name
		if (grepl("^\\$(VC|VC_se|VC_ci|eb\\$ve_prior)$", p)) {
			pw <- if (identical(p, "$eb$ve_prior")) ifelse(names(x) == "s20", 2, 0) else vc_pow(x)
			return(x * s^pw)
		}
		if (identical(p, "$eb$variational$information")) return(x * s^ifelse(names(x) == "signal", 2, 0))
		pw <- match_first(p, powers)
		if (!is.null(pw)) return(if (pw == 0) x else x * s^pw)
		sh <- match_first(p, shifts)
		if (!is.null(sh)) return(x + shift[[sh]] * ls)
		x
	}
	cls <- class(fit)
	out <- walk(unclass(fit), "")
	class(out) <- cls
	out$meta$response_scale <- s
	out
}

# The covariates of a fast fit in the unit it works in (R/design_centre.R): a covariate in dollars beside
# one in shares, or a year, gives the solvers of this route cross products they cannot separate and
# coefficients their tolerances were not written for. The fit therefore runs on each dyadic covariate
# measured from its mean over the observed cells in units of its standard deviation there, and on each
# node covariate measured from its mean over the actors in units of its standard deviation, and is
# returned for the covariates as given (.ae_fit_as_given). The model is equivariant: its coefficient
# prior is set from the spread of the design (.ae_eb_coef_prior).
#
# returns the prep to fit and `unit`: `center` and `scale` by coefficient name, the names of the dyadic
# covariates, and the designs as given. `unit` is NULL when nothing is rescaled
.ae_prep_unit <- function(prep, symmetric = FALSE) {
	parts <- c("X", "W_row", "W_col", "W_row_arr", "W_col_arr")
	given <- prep[intersect(parts, names(prep))]
	center <- numeric(0); scale <- numeric(0); dyad <- character(0); lift <- numeric(0); dyad_at <- integer(0)
	moments <- function(v) {
		v <- v[is.finite(v)]
		if (length(v) < 2L) return(NULL)
		m <- mean(v); sd <- stats::sd(v)
		if (!is.finite(m) || !is.finite(sd) || sd <= 0) return(NULL)
		c(m, sd)
	}
	X <- prep$X
	pd <- if (is.null(X) || length(dim(X)) != 4L) 0L else dim(X)[3L]
	nm_d <- if (pd > 0L) dimnames(X)[[3L]]
	if (pd > 0L && length(nm_d) == pd) {
		seen <- as.vector(.lame_design_seen(prep$Yarr, one_mode = !isTRUE(prep$bip) && prep$nr == prep$nc))
		for (k in seq_len(pd)) {
			ms <- moments(as.vector(X[, , k, ])[seen])
			if (is.null(ms)) next
			X[, , k, ] <- (X[, , k, ] - ms[1L]) / ms[2L]
			center[nm_d[k]] <- ms[1L]; scale[nm_d[k]] <- ms[2L]; lift[nm_d[k]] <- ms[1L]
			dyad_at <- c(dyad_at, k)
		}
		dyad <- names(scale)
		prep$X <- X
	}
	for (side in c("row", "col")) {
		wn <- paste0("W_", side); an <- paste0(wn, "_arr")
		Wm <- prep[[wn]]
		if (!is.matrix(Wm) || !ncol(Wm) || length(colnames(Wm)) != ncol(Wm)) next
		for (j in seq_len(ncol(Wm))) {
			ms <- moments(Wm[, j])
			if (is.null(ms)) next
			Wm[, j] <- (Wm[, j] - ms[1L]) / ms[2L]
			if (length(dim(prep[[an]])) == 3L && dim(prep[[an]])[2L] == ncol(Wm)) prep[[an]][, j, ] <- (prep[[an]][, j, ] - ms[1L]) / ms[2L]
			center[colnames(Wm)[j]] <- ms[1L]; scale[colnames(Wm)[j]] <- ms[2L]
			# a node covariate of a symmetric fit enters as x_i + x_j: twice its centre leaves the level (on
			# either side: a fit saved before 1.4.3 keeps its Xcol covariates apart, as W_col)
			lift[colnames(Wm)[j]] <- ms[1L] * (if (isTRUE(symmetric)) 2 else 1)
		}
		prep[[wn]] <- Wm
	}
	# a name that stands for two covariates cannot carry a unit: the design is fitted as given
	if (!length(scale) || anyDuplicated(names(scale))) {
		prep[names(given)] <- given
		return(list(prep = prep, unit = NULL))
	}
	list(prep = prep, unit = list(
		center = center, scale = scale, lift = lift, dyad = dyad, dyad_at = dyad_at, given = given, work = prep[names(given)]
	))
}

# the map from the coefficients `nm` of the design in the unit `unit` to those of the design as given:
# every slope over the unit of its covariate, the intercept less what the centres lift off the level
# (`unit$lift`) times those slopes. `inverse = TRUE` is the map back, written out since the two units can
# be too far apart for a numerical inverse
.ae_unit_map <- function(nm, unit, inverse = FALSE) {
	J <- diag(length(nm))
	dimnames(J) <- list(nm, nm)
	k <- match(names(unit$scale), nm)
	ok <- !is.na(k)
	i <- match("intercept", nm)
	if (inverse) {
		J[cbind(k[ok], k[ok])] <- unit$scale[ok]
		if (!is.na(i)) J[i, k[ok]] <- unit$lift[ok]
	} else {
		J[cbind(k[ok], k[ok])] <- 1 / unit$scale[ok]
		if (!is.na(i)) J[i, k[ok]] <- -unit$lift[ok] / unit$scale[ok]
	}
	J
}

# the fit of the covariates in the unit `unit` (.ae_prep_unit), returned for the covariates as given:
# the designs, every coefficient and intercept, their covariances and the precisions of their prior.
# `inverse = TRUE` goes the other way: a fit stored for the covariates as given, in the unit
.ae_fit_as_given <- function(fit, unit, inverse = FALSE) {
	if (is.null(unit)) return(fit)
	side <- if (inverse) unit$work else unit$given
	for (k in names(side)) if (!is.null(side[[k]]) && !is.null(fit[[k]])) fit[[k]] <- side[[k]]
	vec <- function(v) {
		if (!is.numeric(v) || is.null(names(v))) return(v)
		stats::setNames(as.vector(.ae_unit_map(names(v), unit, inverse) %*% v), names(v))
	}
	mat <- function(V) {
		if (!is.matrix(V) || is.null(rownames(V)) || !identical(rownames(V), colnames(V))) return(V)
		J <- .ae_unit_map(rownames(V), unit, inverse)
		out <- J %*% V %*% t(J)
		dimnames(out) <- dimnames(V)
		(out + t(out)) / 2
	}
	# rows of coefficient vectors (one per start)
	rows <- function(M) {
		if (!is.matrix(M) || is.null(colnames(M))) return(vec(M))
		out <- M %*% t(.ae_unit_map(colnames(M), unit, inverse))
		dimnames(out) <- dimnames(M)
		out
	}
	# what the centres take off every intercept, from the slopes of the covariates as given: all
	# covariates, or the dyadic ones for the intercept of the iteration, whose node covariates are centred
	# by the estimator
	off <- function(nm) {
		nm <- intersect(nm, names(fit$beta))
		sum(unit$lift[nm] * fit$beta[nm])
	}
	if (inverse) { d_all <- -off(names(unit$scale)); d_dyad <- -off(unit$dyad) }
	fit$beta <- vec(fit$beta)
	if (!inverse) { d_all <- off(names(unit$scale)); d_dyad <- off(unit$dyad) }
	fit$coefficients <- vec(fit$coefficients)
	if (is.numeric(fit$mu)) fit$mu <- fit$mu - d_all
	if (!is.null(fit$multistart_coefficients)) fit$multistart_coefficients <- rows(fit$multistart_coefficients)
	if (!is.null(fit$multistart_alternative$coefficients)) {
		fit$multistart_alternative$coefficients <- vec(fit$multistart_alternative$coefficients)
	}
	eb <- fit$eb
	if (is.list(eb)) {
		eb$gamma <- vec(eb$gamma)
		if (is.numeric(eb$mu_int)) eb$mu_int <- eb$mu_int - d_dyad
		se_from_vcov <- is.matrix(eb$vcov) && is.numeric(eb$se) && length(eb$se) == nrow(eb$vcov) &&
			isTRUE(all.equal(as.vector(eb$se), as.vector(sqrt(pmax(diag(eb$vcov), 0))), tolerance = 1e-10))
		eb$vcov <- mat(eb$vcov)
		eb$vcov_cond <- mat(eb$vcov_cond)
		if (se_from_vcov) eb$se[] <- sqrt(pmax(diag(eb$vcov), 0)) else if (is.numeric(eb$se) && !is.null(names(eb$se))) {
			k <- intersect(names(eb$se), names(unit$scale))
			eb$se[k] <- if (inverse) eb$se[k] * unit$scale[k] else eb$se[k] / unit$scale[k]
		}
		if (is.list(eb$population)) {
			eb$population$vcov <- mat(eb$population$vcov)
			if (is.numeric(eb$population$intercept)) eb$population$intercept <- eb$population$intercept - d_all
		}
		for (view in c("state", "report")) {
			rf <- eb$report_fold[[view]]
			if (!is.list(rf)) next
			rf$coefficients <- vec(rf$coefficients)
			if (is.numeric(rf$mu)) rf$mu <- rf$mu - d_all
			eb$report_fold[[view]] <- rf
		}
		# the report a fit of a build before 1.4.5 kept at its fitted rank beside the columns it dropped
		dr <- eb$retirement$dropped$report
		if (is.list(dr)) {
			dr$coefficients <- vec(dr$coefficients)
			if (is.numeric(dr$mu)) dr$mu <- dr$mu - d_all
			eb$retirement$dropped$report <- dr
		}
		# the precisions of the coefficient prior: of (intercept, dyadic slopes) and of the node slopes
		cp <- eb$coef_prior
		if (is.matrix(cp$th) && nrow(cp$th) == length(unit$dyad) + 1L) {
			Ji <- .ae_unit_map(c("intercept", unit$dyad), unit, inverse = !inverse)
			cp$th <- crossprod(Ji, cp$th %*% Ji)
			cp$th <- (cp$th + t(cp$th)) / 2
			dimnames(cp$th) <- NULL
		}
		if (is.matrix(cp$g) && !is.null(names(eb$gamma)) && nrow(cp$g) == length(eb$gamma)) {
			sg <- unit$scale[names(eb$gamma)]
			sg[!is.finite(sg)] <- 1
			cp$g <- if (inverse) cp$g / outer(as.vector(sg), as.vector(sg)) else cp$g * outer(as.vector(sg), as.vector(sg))
		}
		if (!is.null(cp)) eb$coef_prior <- cp
		fit$eb <- eb
	}
	fit
}

# a stored fast fit in the unit its estimator works in, for what rebuilds its state (a prediction, a
# simulation, a refit): the designs and every coefficient go there together (.ae_fit_as_given(), the
# other way). the unit is that of the fit's own data unless `unit` gives another (a refit on new data);
# it stays on the fit (its entry `.work_unit`), so a fit already there is returned as it is
.ae_fit_to_work <- function(object, unit = NULL) {
	if (!is.null(object[[".work_unit", exact = TRUE]])) return(object)
	if (is.null(unit)) {
		prep <- .ae_prep_from_canonical(
			object$Y, object[["X"]], object$W_row, object$W_col, object$mode,
			object$row_names, object$col_names, object$time_names
		)
		unit <- .ae_prep_unit(prep, isTRUE(object$symmetric))$unit
	}
	out <- .ae_fit_as_given(object, unit, inverse = TRUE)
	out[[".work_unit"]] <- if (is.null(unit)) FALSE else unit
	out
}

# dyadic covariates as given (n_row x n_col x p x periods), in the unit of a fit brought to its working
# unit by .ae_fit_to_work()
.ae_x_to_work <- function(X, object) {
	unit <- object[[".work_unit", exact = TRUE]]
	if (is.null(X) || !is.list(unit) || length(dim(X)) != 4L) return(X)
	for (i in seq_along(unit$dyad)) {
		k <- unit$dyad_at[i]
		if (k <= dim(X)[3L]) X[, , k, ] <- (X[, , k, ] - unit$center[[unit$dyad[i]]]) / unit$scale[[unit$dyad[i]]]
	}
	X
}
