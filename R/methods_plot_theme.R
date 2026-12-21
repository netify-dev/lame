# pieces the plot functions share, one copy each

#' The package's base plot theme: theme_bw without panel border or axis ticks, captions on the
#' left and the legend on top; with strips (TRUE, or "xy" to set the x and y strip text apart),
#' black facet strips with white left-aligned text
#' @keywords internal
#' @noRd
.plot_base_theme <- function(strips = FALSE) {
	th <- ggplot2::theme_bw() +
		ggplot2::theme(
			panel.border = ggplot2::element_blank(),
			plot.caption = ggplot2::element_text(hjust = 0),
			axis.ticks = ggplot2::element_blank(),
			legend.position = "top"
		)
	if (isTRUE(strips)) {
		th <- th + ggplot2::theme(
			strip.background = ggplot2::element_rect(fill = "black", color = "black"),
			strip.text = ggplot2::element_text(color = "white", hjust = 0)
		)
	} else if (identical(strips, "xy")) {
		th <- th + ggplot2::theme(
			strip.background = ggplot2::element_rect(fill = "black", color = "black"),
			strip.text.x = ggplot2::element_text(color = "white", hjust = 0),
			strip.text.y = ggplot2::element_text(color = "white", hjust = 0)
		)
	}
	th
}

#' The periods a faceted plot over time shows: all of them up to six, else six evenly spaced
#' @keywords internal
#' @noRd
.plot_six_periods <- function(n_times) {
	if (n_times <= 6) {
		1:n_times
	} else {
		round(seq(1, n_times, length.out = 6))
	}
}
