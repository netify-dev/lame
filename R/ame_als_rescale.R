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
# a bipartite fit holds one side at scale 1 (.ae_fixed_side) and the other carries the unit, and an
# undirected fit has orthonormal U = V with the unit in L (its factor F carries half)
.ae_factor_powers <- function(fit) {
	if (isTRUE(fit$symmetric)) return(c(U = 0, V = 0, F = 0.5))
	if (identical(fit$mode, "bipartite")) {
		sender_fixed <- length(fit$col_names) > length(fit$row_names)
		return(if (sender_fixed) c(U = 0, V = 1, F = 0) else c(U = 1, V = 0, F = 0))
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
	k_factors <- if (R == 0L) 0 else if (sym) 2 * nr * R * fp[["F"]] * 2 else 2 * R * (nr * eu + nc * ev)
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
		"^\\$(mu|beta|a|b|coefficients|L|UVPM|ULUPM|a_sd|b_sd|UVPM_sd|ULUPM_sd|L_sd|L_ci|multistart_coefficients)$" = 1,
		"^\\$multistart_alternative\\$coefficients$" = 1,
		"^\\$(EZ|fitted|YPM|residuals|Y)(\\$|$)" = 1,
		"^\\$eb\\$(mu_int|a_raw|b_raw|gamma|se|suv)$" = 1,
		"^\\$eb\\$population\\$intercept$" = 1,
		"^\\$eb\\$report_fold\\$(state|report)\\$(mu|coefficients|a|b|UVPM|L|ULUPM)$" = 1,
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
