# diagonal innovation geometry of the regular-grid coefficient sampler, from the saved designs;
# `kinds` the laws the caller handles, `per_actor` whether it handles actor-specific slopes
.lame_beta_transition_scale <- function(object, kinds_ok = c("ar1", "rw1"), per_actor = FALSE) {
	B <- object$BETA
	names_beta <- dimnames(B)[[2L]]
	mask <- object$beta_dynamic_mask
	if (length(dim(B)) != 3L || is.null(names_beta) || anyDuplicated(names_beta) ||
			!is.logical(mask) || length(mask) != length(names_beta) || anyNA(mask)) {
		.lame_abort(
			"Coefficient transitions require named paths and their dynamic mask.",
			class = "lame_beta_transition"
		)
	}
	groups <- object$beta_dynamic_groups
	R <- object$RHO_BETA; V <- object$SIGMA_BETA
	if (length(groups) != length(names_beta) || anyNA(groups[mask]) ||
			!is.matrix(R) || !is.matrix(V) || nrow(R) != dim(B)[1L] || nrow(V) != dim(B)[1L] ||
			!all(groups[mask] %in% colnames(R)) || !all(groups[mask] %in% colnames(V)) ||
			any(!is.finite(R)) || any(!is.finite(V)) || any(abs(R) > 1) || any(V < 0)) {
		.lame_abort(
			"Coefficient paths and transition draws must be finite, nonnegative-scaled and aligned.",
			class = "lame_beta_transition"
		)
	}
	kinds <- .lame_beta_block_kinds(object)
	found <- unique(c(object$dynamic_beta_kind %||% "ar1", kinds))
	if (!all(found %in% kinds_ok)) {
		.lame_abort(
			c(
				"This diagnostic or forecast works on coefficient paths of kind {.or {.val {kinds_ok}}}; this fit has {.val {setdiff(found, kinds_ok)}}.",
				"i" = "The fitted paths are read with {.code coef(fit)} and {.fn trace_plot}; for this diagnostic, refit with {.code dynamic_beta_kind = \"ar1\"} or {.val rw1}."
			),
			class = "lame_beta_transition"
		)
	}
	if (!isTRUE(per_actor) && !is.null(object$dynamic_beta_per_actor)) {
		.lame_abort(
			c(
				"This diagnostic or forecast works on coefficient paths shared by all actors; this fit has actor-specific slopes.",
				"i" = "The actor paths are read with {.code fit$theta_actor_mean}; for this diagnostic, refit without {.arg dynamic_beta_per_actor}."
			),
			class = "lame_beta_transition"
		)
	}
	# scales per unit of time_index: the caller steps them over the gaps or needs equal gaps
	ti <- object$time_index
	if (!is.null(ti) && (!is.numeric(ti) || length(ti) != dim(B)[3L] ||
			any(!is.finite(ti)) || any(diff(ti) <= 0))) {
		.lame_abort(
			"The fit's time_index must be finite and strictly increasing, one value per period.",
			class = "lame_beta_transition"
		)
	}
	X <- object$Xlist
	if (!is.list(X) || length(X) != dim(B)[3L] || !length(X)) {
		.lame_abort(
			"Saved training designs are required to recover coefficient innovation scales.",
			class = "lame_beta_transition"
		)
	}
	xn <- dimnames(X[[1L]])[[3L]]
	if (is.null(xn) || anyDuplicated(xn) || any(
		!vapply(
			X,
			function(x)
				is.numeric(x) && length(dim(x)) == 3L && identical(dimnames(x)[[3L]], xn),
			logical(1)
		)
	)) {
		.lame_abort(
			"Saved training designs must have consistent named coefficient columns.",
			class = "lame_beta_transition"
		)
	}
	stored <- if (isTRUE(object$symmetric)) .lame_node_match(xn, names_beta) else match(xn, names_beta)
	if (anyNA(stored) || !all(seq_along(names_beta) %in% stored)) {
		.lame_abort(
			"The saved design cannot be matched to the stored coefficient paths.",
			class = "lame_beta_transition"
		)
	}
	expanded <- which(mask[stored])
	counts <- tabulate(stored, length(names_beta))
	if (any(counts > if (isTRUE(object$symmetric)) 2L else 1L)) {
		.lame_abort("The saved coefficient layout is ambiguous.", class = "lame_beta_transition")
	}
	XtX <- lapply(X, function(x) crossprod(matrix(x, prod(dim(x)[1:2]), dim(x)[3L])))
	ncells <- lapply(X, function(x) prod(dim(x)[1:2]))
	variance <- numeric(length(names_beta))
	if (isTRUE(object$symmetric)) {
		# one path per stored coefficient on the sum of its design slices (x_i + x_j for a node coefficient)
		S <- outer(stored, seq_along(names_beta), "==") * 1
		lambda <- build_beta_state_scales(
			list(dynamic_idx = which(mask)),
			lapply(XtX, function(m) crossprod(S, m %*% S)),
			ncells
		)[[1L]]
		variance[mask] <- diag(lambda)
	} else {
		# directed and two-mode fits: one path per coefficient
		lambda <- build_beta_state_scales(
			list(dynamic_idx = expanded),
			XtX,
			ncells
		)[[1L]]
		variance[stored[expanded]] <- diag(lambda)
	}
	if (any(!is.finite(variance)) || any(variance[mask] <= 0)) {
		.lame_abort("The fitted coefficient innovation scales are invalid.", class = "lame_beta_transition")
	}
	list(sd = stats::setNames(sqrt(variance), names_beta))
}
