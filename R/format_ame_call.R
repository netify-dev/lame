#' Format AME call for display
#'
#' Creates a readable formula-like representation of the AME model. The
#' terms are read from the fit's own coefficient names and effects, so the
#' line lists exactly the terms of the fit on every route, mode and panel form.
#'
#' @param fit An AME fit object (sampler or fast route)
#' @return A character string representing the model formula
#' @keywords internal
#' @noRd
format_ame_call <- function(fit) {
	# the coefficient names: the draws' (a dynamic fit stores iter x coef x period), else the estimates
	# of a fast fit
	b <- fit[["BETA"]]
	cn <- as.character(if (length(dim(b)) >= 2L) dimnames(b)[[2L]] else names(fit[["coefficients"]]))

	covars <- character(0)
	# the intercept, or one per period
	icpt <- grepl("^intercept(\\[.*\\])?$", cn)
	if (any(icpt)) covars <- c(covars, if (any(cn == "intercept")) "intercept" else "intercept[t]")
	x_names <- cn[!icpt]
	dyad_vars <- grep("_dyad$", x_names, value = TRUE)
	row_vars <- grep("_row$", x_names, value = TRUE)
	col_vars <- grep("_col$", x_names, value = TRUE)
	covars <- c(covars, setdiff(x_names, c(dyad_vars, row_vars, col_vars)))
	for (role in c("dyad", "row", "col")) {
		vars <- switch(role, dyad = dyad_vars, row = row_vars, col = col_vars)
		if (length(vars) > 0) {
			covars <- c(covars, paste0(role, "(", paste(gsub(paste0("_", role, "$"), "", vars), collapse = ", "), ")"))
		}
	}

	# the effects: a sampler fit records rvar, cvar and dcor; a fast fit has an effect when its
	# variance is estimated, and the dyadic correlation unless dcor = FALSE
	is_bipartite <- identical(fit$mode, "bipartite")
	is_symmetric <- isTRUE(fit$symmetric)
	vc <- fit[["VC"]]
	vc_has <- function(k) {
		if (is.matrix(vc)) return(k %in% colnames(vc))
		!is.null(vc) && k %in% names(vc) && is.finite(vc[[k]])
	}
	has_a <- if (!is.null(fit$rvar)) isTRUE(fit$rvar) else vc_has("va")
	has_b <- if (!is.null(fit$cvar)) isTRUE(fit$cvar) else vc_has("vb")
	has_rho <- !is_bipartite && !is_symmetric && !isFALSE(fit$dcor) &&
		(isTRUE(fit$dcor) || (is.null(fit$dcor) && "rho" %in% c(names(vc), colnames(vc))))
	t_ab <- if (isTRUE(fit$dynamic_ab)) ",t" else ""
	effects <- character(0)
	if (is_symmetric) {
		# one nodal effect per actor, entering through both members of a dyad
		if (has_a || has_b) effects <- c(effects, paste0("a[i", t_ab, "]"), paste0("a[j", t_ab, "]"))
	} else {
		if (has_a) effects <- c(effects, paste0("a[i", t_ab, "]"))
		if (has_b) effects <- c(effects, paste0("b[j", t_ab, "]"))
	}
	if (has_rho) effects <- c(effects, "rho*e[ji]")
	t_uv <- if (isTRUE(fit$dynamic_uv)) ",t" else ""
	if (is_bipartite) {
		# bipartite fits may store R_row / R_col without R
		rr <- if (!is.null(fit$R_row)) fit$R_row else if (!is.null(fit$R)) fit$R else 0
		rc <- if (!is.null(fit$R_col)) fit$R_col else if (!is.null(fit$R)) fit$R else 0
		if (rr > 0 && rc > 0) {
			effects <- c(effects, paste0("U[i,1:", rr, t_uv, "] %*% G %*% V[j,1:", rc, t_uv, "]"))
		}
	} else if (!is.null(fit$R) && fit$R > 0) {
		effects <- c(effects, if (is_symmetric) {
			paste0("U[i,1:", fit$R, t_uv, "] %*% L %*% U[j,1:", fit$R, t_uv, "]")
		} else paste0("U[i,1:", fit$R, t_uv, "] %*% V[j,1:", fit$R, t_uv, "]"))
	}

	# a model of its intercept alone reads Y ~ 1, one with no term at all Y ~ 0
	terms <- c(covars, effects)
	if (identical(terms, "intercept")) terms <- "1"
	call_str <- paste0("Y ~ ", if (length(terms)) paste(terms, collapse = " + ") else "0")
	if (!is.null(fit$family)) {
		call_str <- paste0(call_str, ", family = '", fit$family, "'")
	}
	call_str
}
