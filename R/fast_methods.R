# steps that the methods of the two fast fits (ame_als, lame_dynamic_als) share

# the observed response less the fitted values `fv` (a list over the periods), each period with the
# dimnames of its fitted values
#' @keywords internal
#' @noRd
.fast_response_resid <- function(object, fv) {
	lapply(seq_len(object$n_time), function(t) {
		r <- object$Y[, , t] - fv[[t]]
		dimnames(r) <- dimnames(fv[[t]])
		r
	})
}

# the last fields of a fast fit's summary `out`, from the fit `object`: the line on the actors left out,
# the level of the intercept and the model line; the summary takes class `cls`
#' @keywords internal
#' @noRd
.fast_summary_close <- function(out, object, cls) {
	out <- c(
		out,
		list(
			dropped_line = .lame_dropped_line(object$dropped_actors),
			intercept_level = .lame_intercept_level(object),
			model_line = format_ame_call(object)
		)
	)
	class(out) <- cls
	out
}
